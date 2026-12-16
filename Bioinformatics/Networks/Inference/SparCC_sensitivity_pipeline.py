#!/usr/bin/env python3
"""多分组 FastSpar 网络分析及敏感性 / 稳定性检验（由 SparCC_pipeline.py 修改）。

输入：--input-dir 内的 04-D*_otusDF.txt，首列 OTUID，行 OTU、列样本，制表符分割。
运行环境：WSL conda 环境 otu_sparcc（FastSpar、numpy、pandas、scipy、networkx）。

分析设计
  1. 筛选敏感性：每组按 prevalence 20/30/50/70% 分别筛选（mean_relative、
     min_detected_samples 与原脚本相同），各做完整推断：SparCC + 零模型 + p 值。
     筛选后 OTU 集合完全相同的 prevalence 方案共用一次推断，不重复计算。
  2. 选边阈值敏感性：同一推断结果按 |rho| >= 0.5/0.6/0.7/0.8 且显著性条件选边。
     显著性条件由 --edge-test 指定：默认 p，即原始 p <= --p-cutoff（默认 0.001，不用 BH
     结果选边，但仍输出 q_BH 供报告假发现率）；设为 q 时为 BH q <= --q-cutoff。
     结果目录、文件名带标准标签（p0.001 或 q0.05），不同标准的结果互不覆盖。
  3. common-n 稳定性：每组不放回抽取 n = 8/10/12/14 个样本，默认每个 n 抽 100 次；
     可能的组合数不足 100 时取全部组合；n 等于该组样本数时直接使用全样本结果。
     OTU 范围固定为该 prevalence 的全样本筛选集，在子集中为常数（含全零）的 OTU
     不参与计算，其所在 OTU 对记为“未成边”。同一组同一 n 的各 prevalence 共用抽样子集。
     子集只估计 SparCC 相关，不运行零模型，故子集网络仅按 |rho| 定义；
     “参照边恢复率”的参照边来自全样本网络（同时提供显著性过滤与仅 |rho| 两种参照）。

输出目录 --outdir 的主要结果在 summary_<标准标签>/ 下；零模型中间文件写入 --scratch-dir
（建议放在 WSL ext4 上），每次推断成功后删除。中断后用相同参数重跑即可续跑。

示例：
  python SparCC_sensitivity_pipeline.py --input-dir 00-splitGP --outdir SparCC_results \\
      --scratch-dir ~/sparcc_scratch

注意：零模型重采样用于 p 值；common-n 重采样用于稳定性；两者不可混淆。
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
import traceback
import warnings
import zlib
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.stats import spearmanr


SCRIPT_VERSION = "2.1.0"
DEFAULTS = {
    "min_detected_samples": 5,      # 与 prevalence 联合使用（同原脚本）
    "mean_relative": 0.0001,        # 平均相对丰度 0.01%；分母为输入表
    "null_reps": 1000,              # 零模型重采样次数
    "iterations": 100,              # SparCC 内部迭代次数
    "exclude_iterations": 10,
    "exclusion_threshold": 0.1,     # 算法内部参数，不是选边阈值
    "q_cutoff": 0.05,               # 仅 --edge-test q 时用于选边
    "p_cutoff": 0.001,              # 仅 --edge-test p 时用于选边
    "jobs": 10,                    # 零模型 / 子集拟合并发进程，每进程 1 线程
    "threads": 10,                  # 观测数据、零模型计数生成、p 值计算的线程数
    "stability_reps": 100,          # 每个 common-n 的子集抽样次数
    "stable_fraction": 0.8,         # 子集出现频率不低于此值的参照边记为“稳定边”
    "seed": 20261104,
}
LIST_DEFAULTS = {
    "prevalence_levels": "0.2,0.3,0.5,0.7",
    "rho_cutoffs": "0.5,0.6,0.7,0.8",
    "common_n": "8,10,12,14",
}
# 这些参数影响结果；续跑时必须与已有目录完全一致。
RESULT_PARAMETERS = (
    "min_detected_samples", "mean_relative", "null_reps", "iterations",
    "exclude_iterations", "exclusion_threshold", "q_cutoff", "stability_reps",
    "stable_fraction", "seed", "prevalence_levels", "rho_cutoffs", "common_n",
)
LOW_RETENTION = 0.50


def log(message):
    stamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{stamp}] {message}", flush=True)


def write_json(path, data):
    Path(path).write_text(
        json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def file_sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def finite_or_none(value):
    value = float(value)
    return value if math.isfinite(value) else None


def read_counts(path):
    """在 pandas 自动改写重复列名之前检查原始 TSV 表头。"""
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)
        if header is None or len(header) < 4:
            raise ValueError("输入必须是 TSV：第一列 OTU ID，其余列为样本。")
        if any(not name.strip() for name in header):
            raise ValueError("表头存在空名称。")
        if len(set(header[1:])) != len(header[1:]):
            raise ValueError("样本名重复；请先修正，不自动改名。")
        if any(name != name.strip() for name in header):
            raise ValueError("表头含首尾空格，请先修正。")
        for line_no, row in enumerate(reader, start=2):
            if len(row) != len(header):
                raise ValueError(f"第 {line_no} 行的列数与表头不一致。")

    # 先按字符串读取，避免纯数字 OTU ID 的前导零丢失。
    frame = pd.read_csv(path, sep="\t", dtype=str, encoding="utf-8-sig")
    identifiers = frame.iloc[:, 0]
    if identifiers.isna().any() or identifiers.str.strip().eq("").any():
        raise ValueError("OTU ID 存在缺失。")
    if identifiers.duplicated().any():
        raise ValueError("OTU ID 重复；请先核验是否应合并。")
    if not identifiers.eq(identifiers.str.strip()).all():
        raise ValueError("OTU ID 含首尾空格，请先修正。")

    otu = frame.iloc[:, 1:].apply(pd.to_numeric, errors="raise")
    otu.index = identifiers.to_numpy()
    otu.index.name = "OTU_ID"
    values = otu.to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("计数存在缺失、无穷值或负值。")
    if not np.equal(values, np.floor(values)).all():
        raise ValueError("本脚本要求原始整数 reads counts，不能输入相对丰度。")
    if (values > np.iinfo(np.int64).max).any():
        raise ValueError("计数超出 int64 范围。")
    otu = otu.astype(np.int64)
    if (otu.sum(axis=0) == 0).any():
        bad = otu.columns[otu.sum(axis=0) == 0].tolist()
        raise ValueError(f"存在表内总计数为零的样本：{bad}")
    return otu, header[0]


def scenario_tag(prevalence):
    return f"prev{round(prevalence * 100):02d}"


def edge_label(args):
    cutoff = args.p_cutoff if args.edge_test == "p" else args.q_cutoff
    return f"{args.edge_test}{cutoff:g}"


def passes_edge_test(frame, args):
    return frame.p <= args.p_cutoff if args.edge_test == "p" else frame.q_BH <= args.q_cutoff


def discover_groups(args):
    groups = {}
    for path in args.input_dir.glob("04-D*_otusDF.txt"):
        groups[re.fullmatch(r"04-(D\d+)_otusDF\.txt", path.name).group(1)] = path
    if not groups:
        raise FileNotFoundError(f"{args.input_dir} 内没有 04-D*_otusDF.txt。")
    if args.groups:
        missing = set(args.groups) - set(groups)
        if missing:
            raise FileNotFoundError(f"找不到分组：{sorted(missing)}")
        groups = {name: groups[name] for name in args.groups}
    # 小表先跑：耗时短，能尽早发现问题，也能先得到部分结果。
    return dict(sorted(groups.items(), key=lambda item: item[1].stat().st_size))


def check_manifest(args, groups):
    current = {
        "parameters": {name: getattr(args, name) for name in RESULT_PARAMETERS},
        "input_sha256": {name: file_sha256(path) for name, path in groups.items()},
    }
    path = args.outdir / "run_manifest.json"
    args.outdir.mkdir(parents=True, exist_ok=True)
    if path.exists():
        previous = read_json(path)
        if previous["parameters"] != current["parameters"]:
            raise ValueError("输出目录已有结果且参数不同；请换新目录，避免混入旧结果。")
        for name, value in current["input_sha256"].items():
            if previous["input_sha256"].get(name, value) != value:
                raise ValueError(f"{name} 的输入表已变化；请换新目录。")
        current["input_sha256"] = {**previous["input_sha256"], **current["input_sha256"]}
        current["first_started_utc"] = previous["first_started_utc"]
    else:
        current["first_started_utc"] = datetime.now(timezone.utc).isoformat()
    current["script_version"] = SCRIPT_VERSION
    write_json(path, current)


# ---------------------------------------------------------------------------
# prepare：prevalence 筛选
# ---------------------------------------------------------------------------

def prepare_group(group, input_path, args):
    otu, original_header = read_counts(input_path)
    group_dir = args.outdir / group
    group_dir.mkdir(parents=True, exist_ok=True)
    relative = otu.div(otu.sum(axis=0), axis=1)
    n_detected = (otu > 0).sum(axis=1)
    prevalence = n_detected / otu.shape[1]
    mean_relative = relative.mean(axis=1)
    variable_counts = otu.nunique(axis=1) > 1
    variable_relative = relative.var(axis=1) > 0

    audit = pd.DataFrame({
        "n_detected": n_detected,
        "prevalence": prevalence,
        "mean_relative_abundance": mean_relative,
        "max_relative_abundance": relative.max(axis=1),
        "highest_abundance_sample": relative.idxmax(axis=1),
        "variable_counts": variable_counts,
        "variable_relative": variable_relative,
    })
    sensitivity = []
    per_sample = []
    seen_hashes = {}
    for cutoff in args.prevalence_levels:
        tag = scenario_tag(cutoff)
        required = max(args.min_detected_samples, math.ceil(cutoff * otu.shape[1] - 1e-12))
        keep = (
            (n_detected >= required)
            & (mean_relative >= args.mean_relative)
            & variable_counts
            & variable_relative
        )
        audit[f"retained_{tag}"] = keep
        selected = otu.loc[keep]
        retention = selected.sum(axis=0) / otu.sum(axis=0)
        n_taxa = selected.shape[0]
        row = {
            "group": group,
            "prevalence_cutoff": cutoff,
            "samples": otu.shape[1],
            "input_otus": otu.shape[0],
            "min_detections_required": required,
            "effective_prevalence": required / otu.shape[1],
            "retained_otus": n_taxa,
            "tested_pairs": n_taxa * (n_taxa - 1) // 2,
            "retained_zero_fraction": float((selected == 0).to_numpy().mean()) if n_taxa else None,
            "pooled_count_retention": float(selected.to_numpy().sum() / otu.to_numpy().sum()),
            "sample_retention_min": float(retention.min()),
            "sample_retention_median": float(retention.median()),
            "sample_retention_max": float(retention.max()),
            "lowest_retention_sample": str(retention.idxmin()),
            f"samples_retention_below_{LOW_RETENTION:g}": int((retention < LOW_RETENTION).sum()),
        }
        per_sample.extend({
            "group": group, "prevalence_cutoff": cutoff,
            "Sample_ID": sample, "retained_fraction": float(value),
        } for sample, value in retention.items())
        if n_taxa < 4 or (selected.sum(axis=0) == 0).any():
            row["status"] = "skipped_too_few_otus_or_empty_sample"
            row["inference_id"] = None
            row["same_otus_as"] = None
            sensitivity.append(row)
            log(f"{group} {tag}: 筛选后不可运行（{n_taxa} OTU 或存在空样本），跳过。")
            continue

        scenario = group_dir / tag
        scenario.mkdir(exist_ok=True)
        table = scenario / "otu_filtered.tsv"
        selected.to_csv(table, sep="\t", index_label="#OTU ID")
        audit.loc[keep].to_csv(scenario / "otu_attributes.tsv", sep="\t", index_label="OTU_ID")
        pd.DataFrame({
            "input_table_counts": otu.sum(axis=0),
            "retained_counts": selected.sum(axis=0),
            "retained_fraction": retention,
            "input_detected_otus": (otu > 0).sum(axis=0),
            "retained_detected_otus": (selected > 0).sum(axis=0),
        }).to_csv(scenario / "sample_filter_audit.tsv", sep="\t", index_label="Sample_ID")
        digest = file_sha256(table)
        inference_id = digest[:12]
        row["status"] = "ready"
        row["inference_id"] = inference_id
        row["same_otus_as"] = seen_hashes.get(digest)
        seen_hashes.setdefault(digest, tag)
        sensitivity.append(row)
        write_json(scenario / "input_qc.json", {
            "script_version": SCRIPT_VERSION,
            "group": group,
            "input_filename": input_path.name,
            "input_sha256": file_sha256(input_path),
            "original_first_column": original_header,
            "samples": otu.shape[1],
            "sample_names": otu.columns.tolist(),
            "sample_table_counts_min": int(otu.sum(axis=0).min()),
            "sample_table_counts_median": float(otu.sum(axis=0).median()),
            "sample_table_counts_max": int(otu.sum(axis=0).max()),
            "input_zero_fraction": float((otu == 0).to_numpy().mean()),
            "prevalence_cutoff": cutoff,
            "minimum_detections_required": required,
            "mean_relative_cutoff": args.mean_relative,
            "retained_otus": n_taxa,
            "tested_pairs": row["tested_pairs"],
            "denominator_note": "相对丰度和保留比例的分母仅为此输入表内各样本的计数总和。",
            "filtered_input_sha256": digest,
            "inference_id": inference_id,
        })
        log(f"{group} {tag}: 要求 >= {required}/{otu.shape[1]} 样本检出；保留 {n_taxa} OTU，"
            f"{row['tested_pairs']} 对；样本最低计数保留率 {row['sample_retention_min']:.2%}"
            + (f"；OTU 集合与 {row['same_otus_as']} 相同，共用推断" if row["same_otus_as"] else ""))
    audit.to_csv(group_dir / "otu_filter_audit.tsv", sep="\t", index_label="OTU_ID")
    pd.DataFrame(sensitivity).to_csv(group_dir / "prevalence_sensitivity.tsv", sep="\t", index=False)
    pd.DataFrame(per_sample).to_csv(group_dir / "prevalence_sample_retention.tsv", sep="\t", index=False)


def ready_scenarios(group, args):
    """返回 [(prevalence, tag, scenario_dir, qc)]，只含筛选后可运行的方案。"""
    output = []
    for cutoff in args.prevalence_levels:
        tag = scenario_tag(cutoff)
        scenario = args.outdir / group / tag
        if (scenario / "input_qc.json").exists():
            qc = read_json(scenario / "input_qc.json")
            if file_sha256(scenario / "otu_filtered.tsv") != qc["filtered_input_sha256"]:
                raise ValueError(f"{group} {tag} 的计数表发生变化；请用新目录重新运行。")
            output.append((cutoff, tag, scenario, qc))
    return output


# ---------------------------------------------------------------------------
# infer：FastSpar 观测值 + 零模型 + p 值
# ---------------------------------------------------------------------------

def read_square(path, identifiers):
    """严格校验 OTU 配对顺序；不靠矩阵位置盲目对齐。"""
    frame = pd.read_csv(path, sep="\t", dtype=str)
    frame.index = frame.iloc[:, 0].astype(str)
    frame = frame.iloc[:, 1:].apply(pd.to_numeric, errors="raise")
    frame.columns = frame.columns.astype(str)
    if not frame.index.is_unique or not frame.columns.is_unique:
        raise ValueError(f"矩阵标识符重复：{path}")
    expected = set(identifiers)
    if set(frame.index) != expected or set(frame.columns) != expected:
        raise ValueError(f"矩阵 OTU 集合与输入不一致：{path}")
    # 官方 fastspar_pvalues 按磁盘位置比较，不读取 OTU 标签来重新对齐。
    # 因此这里必须拒绝顺序变化，不能只在内存中重排后继续。
    if frame.index.tolist() != list(identifiers) or frame.columns.tolist() != list(identifiers):
        raise ValueError(f"矩阵 OTU 顺序与输入不一致：{path}")
    values = frame.to_numpy(dtype=float)
    if not np.isfinite(values).all() or not np.allclose(values, values.T, atol=1e-8):
        raise ValueError(f"矩阵非有限或不对称：{path}")
    return frame


def find_binary(name, args):
    candidate = (args.fastspar_dir / name) if args.fastspar_dir else None
    executable = str(candidate) if candidate and candidate.is_file() else shutil.which(name)
    if not executable:
        raise FileNotFoundError(f"找不到 {name}；请激活 FastSpar 环境，或指定 --fastspar-dir。")
    return executable


def run_command(command, log_path):
    # 不经过 shell 解释，路径含空格也可处理；stdin 置空，避免后台运行时等待交互。
    env = os.environ.copy()
    env["OPENBLAS_NUM_THREADS"] = "1"
    with Path(log_path).open("w", encoding="utf-8") as handle:
        handle.write("COMMAND_JSON: " + json.dumps(command, ensure_ascii=False) + "\n")
        handle.flush()
        result = subprocess.run(
            command, stdout=handle, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, env=env
        )
    if result.returncode:
        raise RuntimeError(f"外部程序退出码 {result.returncode}；详见 {log_path}")


def sparcc_options(args):
    return ["--iterations", str(args.iterations), "-x", str(args.exclude_iterations),
            "--threshold", str(args.exclusion_threshold), "--yes"]


def run_pool(items, worker, jobs, label):
    """并发执行；任一任务失败时取消尚未开始的任务并抛出错误。"""
    total = len(items)
    interval = max(1, min(100, total // 10))
    pool = ThreadPoolExecutor(max_workers=jobs)
    started = time.monotonic()
    try:
        futures = [pool.submit(worker, item) for item in items]
        for done, future in enumerate(as_completed(futures), start=1):
            future.result()
            if done % interval == 0 or done == total:
                elapsed = time.monotonic() - started
                log(f"{label}：{done}/{total}，已用 {elapsed / 60:.1f} 分钟，"
                    f"预计剩余 {elapsed / done * (total - done) / 60:.1f} 分钟")
    except BaseException:
        pool.shutdown(wait=True, cancel_futures=True)
        raise
    pool.shutdown(wait=True)


def infer_scenario(group, tag, scenario, qc, args, binaries, versions):
    """运行官方 FastSpar；保留官方 exact p 值估计方式。"""
    inference = args.outdir / group / "inference" / qc["inference_id"]
    manifest_path = inference / "fastspar_run.json"
    if manifest_path.exists() and read_json(manifest_path).get("status") == "complete":
        log(f"{group} {tag}: 推断 {qc['inference_id']} 已完成，复用。")
        return
    logs = inference / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    scratch = args.scratch_dir / group / "inference" / qc["inference_id"]
    null_counts = scratch / "null_counts"
    null_cor = scratch / "null_correlations"
    null_logs = scratch / "logs"
    for path in (null_counts, null_cor, null_logs):
        path.mkdir(parents=True, exist_ok=True)
    table = scenario / "otu_filtered.tsv"
    identifiers = pd.read_csv(scenario / "otu_attributes.tsv", sep="\t", dtype=str).iloc[:, 0].tolist()
    manifest = {
        "status": "running",
        "script_version": SCRIPT_VERSION,
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "versions": versions,
        "filtered_input_sha256": qc["filtered_input_sha256"],
        "parameters": {key: getattr(args, key) for key in (
            "iterations", "exclude_iterations", "exclusion_threshold", "null_reps",
            "threads", "jobs", "seed"
        )},
        "p_method": "fastspar_pvalues default exact estimator; no --pseudo flag",
        "p_value_precision_note": "FastSpar 1.0.0 的 p 值矩阵写出时保留 4 位小数。",
        "resampling_note": "按 OTU 独立跨样本重采样的零模型；不是整样本稳定性 bootstrap。",
    }
    write_json(manifest_path, manifest)
    start = time.monotonic()
    common = sparcc_options(args)
    try:
        log(f"{group} {tag}: 计算观测数据的 SparCC 相关性（{len(identifiers)} OTU）……")
        run_command([
            binaries["fastspar"], "--otu_table", str(table),
            "--correlation", str(inference / "sparcc_cor.tsv"),
            "--covariance", str(inference / "sparcc_cov.tsv"),
            *common, "--threads", str(args.threads), "--seed", str(args.seed),
        ], logs / "observed.log")
        read_square(inference / "sparcc_cor.tsv", identifiers)

        log(f"{group} {tag}: 生成 {args.null_reps} 份零模型计数表……")
        run_command([
            binaries["fastspar_bootstrap"], "--otu_table", str(table),
            "--number", str(args.null_reps), "--prefix", str(null_counts / "otu"),
            "--threads", str(args.threads), "--seed", str(args.seed + 1),
        ], logs / "null_counts.log")
        inputs = [null_counts / f"otu_{index}.tsv" for index in range(args.null_reps)]
        if len(list(null_counts.glob("otu_*.tsv"))) != args.null_reps or not all(p.is_file() for p in inputs):
            raise RuntimeError("零模型计数文件缺失或数量不正确；检查 null_counts.log。")

        def fit_null(index):
            final = null_cor / f"cor_otu_{index}.tsv"
            if final.exists():     # 续跑：已验证并改名的结果不重算
                return
            partial = null_cor / f"partial_{index}.tsv"
            covariance = null_cor / f"cov_{index}.tsv"
            log_file = null_logs / f"null_{index}.log"
            run_command([
                binaries["fastspar"], "--otu_table", str(inputs[index]),
                "--correlation", str(partial), "--covariance", str(covariance),
                *common, "--threads", "1", "--seed", str(args.seed + index + 2),
            ], log_file)
            # 某些版本发生错误时仍返回 0，因此还要检查文件内容。
            read_square(partial, identifiers)
            os.replace(partial, final)
            covariance.unlink()
            log_file.unlink()

        log(f"{group} {tag}: 重估零模型相关性，{args.jobs} 个并发进程，每进程 1 线程。")
        run_pool(list(range(args.null_reps)), fit_null, args.jobs, f"{group} {tag} 零模型")
        if len(list(null_cor.glob("cor_otu_*.tsv"))) != args.null_reps:
            raise RuntimeError("零模型相关矩阵数量与设定不符。")

        log(f"{group} {tag}: 计算双侧 p 值……")
        run_command([
            binaries["fastspar_pvalues"], "--otu_table", str(table),
            "--correlation", str(inference / "sparcc_cor.tsv"),
            "--prefix", str(null_cor / "cor_otu_"),
            "--permutations", str(args.null_reps),
            "--outfile", str(inference / "sparcc_p.tsv"),
            "--threads", str(args.threads),
        ], logs / "pvalues.log")
        read_square(inference / "sparcc_p.tsv", identifiers)
        manifest["status"] = "complete"
        manifest["completed_null_fits"] = args.null_reps
        manifest["matrix_sha256"] = {
            name: file_sha256(inference / name)
            for name in ("sparcc_cor.tsv", "sparcc_cov.tsv", "sparcc_p.tsv")
        }
    except BaseException as error:
        manifest["status"] = "failed"
        manifest["error"] = str(error)
        raise
    finally:
        manifest["elapsed_seconds"] = round(time.monotonic() - start, 3)
        write_json(manifest_path, manifest)
    shutil.rmtree(scratch)     # 仅删除本次推断的零模型中间文件
    log(f"{group} {tag}: 推断完成，用时 {manifest['elapsed_seconds'] / 60:.1f} 分钟。")


# ---------------------------------------------------------------------------
# network：选边与网络指标
# ---------------------------------------------------------------------------

def adjust_bh(pvalues):
    """Benjamini-Hochberg 校正；输入为全部唯一 OTU 对的 p 值。"""
    pvalues = np.asarray(pvalues, dtype=float)
    order = np.argsort(pvalues, kind="stable")
    scaled = pvalues[order] * pvalues.size / np.arange(1, pvalues.size + 1)
    adjusted_sorted = np.minimum.accumulate(scaled[::-1])[::-1]
    adjusted = np.empty_like(adjusted_sorted)
    adjusted[order] = np.minimum(adjusted_sorted, 1.0)
    return adjusted


def load_pairs(scenario, qc, args):
    inference = args.outdir / qc["group"] / "inference" / qc["inference_id"]
    run = read_json(inference / "fastspar_run.json")
    if run.get("status") != "complete":
        raise ValueError(f"推断 {qc['inference_id']} 尚未完整成功；不导出网络。")
    for name, expected_hash in run["matrix_sha256"].items():
        if file_sha256(inference / name) != expected_hash:
            raise ValueError(f"推断结果已被修改：{inference / name}；请核验来源。")
    identifiers = pd.read_csv(scenario / "otu_attributes.tsv", sep="\t", dtype=str).iloc[:, 0].tolist()
    correlation = read_square(inference / "sparcc_cor.tsv", identifiers)
    p_matrix = read_square(inference / "sparcc_p.tsv", identifiers)
    i, j = np.triu_indices(len(identifiers), k=1)
    rho = correlation.to_numpy()[i, j]
    pvalues = p_matrix.to_numpy()[i, j]
    if (np.abs(rho) > 1.000001).any():
        raise ValueError("相关系数超出 [-1, 1]，请检查算法输出。")
    if (pvalues <= 0).any() or (pvalues > 1).any():
        raise ValueError(
            "p 值含 0 或超出范围。FastSpar 1.0.0 仅写 4 位小数；"
            "不能把 0.0000 当真实零概率，请核验零模型估计后再校正。"
        )
    labels = np.asarray(identifiers)
    pairs = pd.DataFrame({
        "source": labels[i], "target": labels[j], "rho": rho,
        "p": pvalues, "q_BH": adjust_bh(pvalues),
        "sign": np.where(rho > 0, "positive", np.where(rho < 0, "negative", "zero")),
        "weight": np.abs(rho),
    })
    return pairs, identifiers


def graph_metrics(graph, seed):
    """返回 (图级指标 dict, 节点指标 DataFrame)。模块划分用 |rho| 加权的 Louvain。"""
    nodes = list(graph.nodes)
    n = graph.number_of_nodes()
    m = graph.number_of_edges()
    components = sorted(nx.connected_components(graph), key=len, reverse=True)
    lcc = graph.subgraph(components[0])
    core = graph.subgraph([node for node in nodes if graph.degree(node) > 0])
    table = pd.DataFrame(index=pd.Index(nodes, name="OTU_ID"))
    table["degree"] = pd.Series(dict(graph.degree()))
    table["strength_abs"] = pd.Series(dict(graph.degree(weight="weight")))
    table["positive_degree"] = pd.Series({
        node: sum(graph[node][other]["rho"] > 0 for other in graph[node]) for node in graph
    })
    table["negative_degree"] = table.degree - table.positive_degree
    table["betweenness"] = pd.Series(nx.betweenness_centrality(graph))
    table["closeness"] = pd.Series(nx.closeness_centrality(graph))
    table["clustering"] = pd.Series(nx.clustering(graph))
    table["module"] = -1
    table["within_module_z"] = np.nan
    table["participation"] = np.nan
    table["zipi_role"] = "isolate"

    metrics = {
        "n_tested_otus": n,
        "n_connected_otus": core.number_of_nodes(),
        "n_isolates": n - core.number_of_nodes(),
        "n_edges": m,
        "mean_degree_all_tested_otus": 2 * m / n,
        "mean_degree_connected_otus": 2 * m / core.number_of_nodes() if m else 0.0,
        "density_all_tested_otus": nx.density(graph),
        "density_connected_otus": nx.density(core) if m else 0.0,
        "connected_components_including_isolates": len(components),
        "connected_components_nontrivial": sum(len(c) > 1 for c in components),
        "largest_component_size": len(components[0]) if m else 0,
        "largest_component_fraction": len(components[0]) / n if m else 0.0,
        "transitivity": nx.transitivity(graph),
        "average_clustering_connected_otus": nx.average_clustering(core) if m else None,
        "largest_component_mean_path_length": nx.average_shortest_path_length(lcc) if m else None,
        "largest_component_diameter": nx.diameter(lcc) if m else None,
        "degree_assortativity": None,
        "n_modules": 0,
        "modularity": None,
        "n_network_hubs": 0, "n_module_hubs": 0, "n_connectors": 0, "n_peripherals": 0,
    }
    if m:
        with warnings.catch_warnings(), np.errstate(all="ignore"):
            warnings.simplefilter("ignore")
            metrics["degree_assortativity"] = finite_or_none(nx.degree_assortativity_coefficient(core))
        communities = sorted(
            nx.community.louvain_communities(core, weight="weight", seed=seed),
            key=lambda c: (-len(c), sorted(c)),
        )
        metrics["n_modules"] = len(communities)
        metrics["modularity"] = finite_or_none(nx.community.modularity(core, communities, weight="weight"))
        membership = {node: rank for rank, c in enumerate(communities, start=1) for node in c}
        for rank, community in enumerate(communities, start=1):
            within = pd.Series({node: sum(other in community for other in graph[node]) for node in community})
            spread = within.std(ddof=0)
            z = (within - within.mean()) / spread if spread > 0 else within * 0.0
            for node in community:
                shares = np.bincount([membership[other] for other in graph[node]]) / graph.degree(node)
                participation = 1.0 - float(np.sum(shares ** 2))
                # 角色阈值采用 Olesen 等常用标准：Zi 2.5、Pi 0.62。
                if z[node] >= 2.5:
                    role = "network_hub" if participation >= 0.62 else "module_hub"
                else:
                    role = "connector" if participation >= 0.62 else "peripheral"
                table.loc[node, ["module", "within_module_z", "participation", "zipi_role"]] = [
                    rank, float(z[node]), participation, role,
                ]
        roles = table.zipi_role.value_counts()
        metrics["n_network_hubs"] = int(roles.get("network_hub", 0))
        metrics["n_module_hubs"] = int(roles.get("module_hub", 0))
        metrics["n_connectors"] = int(roles.get("connector", 0))
        metrics["n_peripherals"] = int(roles.get("peripheral", 0))
    return metrics, table


def network_scenario(group, tag, scenario, qc, prevalence, args):
    pairs, identifiers = load_pairs(scenario, qc, args)
    if not (scenario / "all_pairs.csv.gz").exists():
        pairs.to_csv(scenario / "all_pairs.csv.gz", index=False, float_format="%.12g")
    label = edge_label(args)
    passes_test = passes_edge_test(pairs, args)
    attributes =pd.read_csv(scenario / "otu_attributes.tsv", sep="\t", index_col=0)
    attributes.index = attributes.index.astype(str)
    attribute_columns = ["n_detected", "prevalence", "mean_relative_abundance",
                         "max_relative_abundance", "highest_abundance_sample"]
    rows = []
    for cutoff in args.rho_cutoffs:
        # q_BH 始终对全部 OTU 对计算；选边再结合效应量和所选的显著性条件。
        passes_rho = (pairs.rho != 0) & (pairs.weight >= cutoff)
        edges = pairs.loc[passes_rho & passes_test].copy()
        output = scenario / f"network_r{cutoff:g}_{label}"
        output.mkdir(exist_ok=True)
        edges.to_csv(output / "network_edges.csv", index=False, float_format="%.12g")
        graph = nx.from_pandas_edgelist(
            edges, "source", "target", edge_attr=["rho", "p", "q_BH", "sign", "weight"],
            create_using=nx.Graph(),
        )
        graph.add_nodes_from(identifiers)       # 保留全部检验 OTU，包括孤立节点
        metrics, node_table = graph_metrics(graph, args.seed)
        nodes = attributes[attribute_columns].join(node_table)
        nodes.to_csv(output / "network_nodes.csv", index_label="OTU_ID", float_format="%.12g")
        for node, values in nodes.to_dict(orient="index").items():
            graph.nodes[node].update({
                key: (value.item() if hasattr(value, "item") else value)
                for key, value in values.items() if not (isinstance(value, float) and math.isnan(value))
            })
        nx.write_graphml(graph, output / "sparcc_network.graphml")
        summary = {
            "group": group,
            "prevalence_cutoff": prevalence,
            "rho_cutoff": cutoff,
            "edge_test": args.edge_test,
            "edge_test_cutoff": args.p_cutoff if args.edge_test == "p" else args.q_cutoff,
            "n_samples": qc["samples"],
            "n_tested_pairs": len(pairs),
            "inference_id": qc["inference_id"],
            "n_positive_edges": int((edges.rho > 0).sum()),
            "n_negative_edges": int((edges.rho < 0).sum()),
            "positive_edge_fraction": finite_or_none((edges.rho > 0).mean()) if len(edges) else None,
            "mean_abs_rho_edges": finite_or_none(edges.weight.mean()) if len(edges) else None,
            **metrics,
            # 诊断列：说明边数变化来自效应量阈值还是多重校正。
            "n_pairs_rho_only": int(passes_rho.sum()),
            "n_pairs_rho_and_raw_p05": int((passes_rho & (pairs.p <= 0.05)).sum()),
            "n_pairs_rho_and_p_cutoff": int((passes_rho & (pairs.p <= args.p_cutoff)).sum()),
            "n_pairs_rho_and_q_cutoff": int((passes_rho & (pairs.q_BH <= args.q_cutoff)).sum()),
            # 显著性条件筛出的全部 OTU 对（未叠加 |rho|）中最大的 q_BH，即 BH 估计的假发现率。
            "estimated_fdr_edge_test": finite_or_none(pairs.q_BH[passes_test].max()) if passes_test.any() else None,
            "null_reps": args.null_reps,
            "minimum_raw_p": float(pairs.p.min()),
            "minimum_q_BH": float(pairs.q_BH.min()),
            "n_pairs_q_pass_any_rho": int((pairs.q_BH <= args.q_cutoff).sum()),
            "interpretation": "无向丰度关联网络；正/负关联不等同于促进/竞争。",
        }
        write_json(output / "network_summary.json", summary)
        rows.append(summary)
        log(f"{group} {tag} |rho|>={cutoff:g}: {summary['n_edges']} 条边"
            f"（仅 |rho| 过滤 {summary['n_pairs_rho_only']} 对），"
            f"{summary['n_connected_otus']}/{summary['n_tested_otus']} OTU 有连接。")
    pd.DataFrame(rows).to_csv(scenario / f"network_metrics_{label}.tsv", sep="\t", index=False)


# ---------------------------------------------------------------------------
# stability：common-n 样本重采样
# ---------------------------------------------------------------------------

def choose_subsets(group, samples, n, args):
    """不放回抽样；同一 group、n 的所有 prevalence 使用同一批子集。"""
    total = math.comb(len(samples), n)
    if n == len(samples):
        return [tuple(samples)]
    if total <= args.stability_reps:
        return list(itertools.combinations(samples, n))
    rng = np.random.default_rng([args.seed, zlib.crc32(group.encode()), n])
    chosen, seen = [], set()
    while len(chosen) < args.stability_reps:
        positions = tuple(sorted(rng.choice(len(samples), size=n, replace=False).tolist()))
        if positions not in seen:
            seen.add(positions)
            chosen.append(tuple(samples[position] for position in positions))
    return chosen


def fit_subset(table, subset, identifiers, path, seed, args, binary):
    """返回写入 path 的上三角 rho（float32）；常数 OTU 涉及的 OTU 对为 NaN。"""
    if path.exists():
        return
    selected = table[list(subset)]
    selected = selected.loc[selected.nunique(axis=1) > 1]
    if selected.shape[0] < 4:
        raise ValueError(f"子集 {subset} 去除常数 OTU 后少于 4 个 OTU。")
    stem = path.with_suffix("")
    counts, correlation, covariance, log_file = (
        Path(f"{stem}{suffix}") for suffix in (".counts.tsv", ".cor.tsv", ".cov.tsv", ".log")
    )
    selected.to_csv(counts, sep="\t", index_label="#OTU ID")
    run_command([
        binary, "--otu_table", str(counts), "--correlation", str(correlation),
        "--covariance", str(covariance), *sparcc_options(args),
        "--threads", "1", "--seed", str(seed),
    ], log_file)
    kept = selected.index.tolist()
    frame = read_square(correlation, kept)
    position = {name: index for index, name in enumerate(identifiers)}
    indices = [position[name] for name in kept]
    matrix = np.full((len(identifiers), len(identifiers)), np.nan, dtype=np.float32)
    matrix[np.ix_(indices, indices)] = frame.to_numpy(dtype=np.float32)
    partial = Path(f"{stem}.partial.npy")
    with partial.open("wb") as handle:
        np.save(handle, matrix[np.triu_indices(len(identifiers), k=1)])
    os.replace(partial, path)
    for temporary in (counts, correlation, covariance, log_file):
        temporary.unlink()


def replicate_metrics(positive, negative, valid_otus, shape_i, shape_j, n_otus):
    edges = int(positive.sum() + negative.sum())
    row = {
        "n_edges": edges,
        "n_positive_edges": int(positive.sum()),
        "n_negative_edges": int(negative.sum()),
        "n_tested_otus": valid_otus,
        "density": 2 * edges / (valid_otus * (valid_otus - 1)) if valid_otus > 1 else None,
        "mean_degree": 2 * edges / valid_otus if valid_otus else None,
    }
    selected = positive | negative
    upper = sparse.csr_matrix(
        (np.ones(edges, dtype=np.float64), (shape_i[selected], shape_j[selected])),
        shape=(n_otus, n_otus),
    )
    adjacency = upper + upper.T
    degree = np.asarray(adjacency.sum(axis=1)).ravel()
    row["n_connected_otus"] = int((degree > 0).sum())
    if edges:
        _, labels = connected_components(adjacency, directed=False)
        row["largest_component_fraction"] = int(np.bincount(labels).max()) / valid_otus
        triangles_x6 = float((adjacency @ adjacency).multiply(adjacency).sum())
        triples_x2 = float((degree * (degree - 1)).sum())
        row["transitivity"] = triangles_x6 / triples_x2 if triples_x2 else 0.0
    else:
        row["largest_component_fraction"] = 0.0
        row["transitivity"] = 0.0
    return row


def stability_scenario(group, tag, scenario, qc, prevalence, args, binary):
    table = pd.read_csv(scenario / "otu_filtered.tsv", sep="\t", dtype=str).set_index("#OTU ID").astype(np.int64)
    identifiers = table.index.tolist()
    samples = table.columns.tolist()
    pairs = pd.read_csv(scenario / "all_pairs.csv.gz", dtype={"source": str, "target": str})
    i, j = np.triu_indices(len(identifiers), k=1)
    labels = np.asarray(identifiers)
    if not (pairs.source.to_numpy() == labels[i]).all() or not (pairs.target.to_numpy() == labels[j]).all():
        raise ValueError("all_pairs 的 OTU 对顺序与上三角不一致。")
    rho_full = pairs.rho.to_numpy()
    passes_test = passes_edge_test(pairs, args).to_numpy()
    work =args.scratch_dir / group / "stability" / qc["inference_id"]

    replicate_rows, summary_rows = [], []
    lowest = min(args.rho_cutoffs)
    for n in args.common_n:
        if n > len(samples):
            log(f"{group} {tag}: 样本数 {len(samples)} < n={n}，跳过。")
            continue
        subsets = choose_subsets(group, samples, n, args)
        is_full = n == len(samples)
        if is_full:
            matrix = rho_full[np.newaxis, :].astype(np.float32)
        else:
            directory = work / f"n{n}"
            directory.mkdir(parents=True, exist_ok=True)
            paths = [directory / f"rep{rep}.npy" for rep in range(len(subsets))]
            log(f"{group} {tag}: n={n}，拟合 {len(subsets)} 个样本子集。")
            run_pool(
                list(range(len(subsets))),
                lambda rep: fit_subset(
                    table, subsets[rep], identifiers, paths[rep],
                    args.seed + n * 10000 + rep, args, binary,
                ),
                args.jobs, f"{group} {tag} n={n}",
            )
            matrix = np.stack([np.load(path) for path in paths])

        finite = np.isfinite(matrix)
        # 与阈值无关的逐子集指标只算一次。
        agreement = []
        for rep, subset in enumerate(subsets):
            usable = finite[rep]
            agreement.append({
                "valid_otus": len(identifiers) if is_full else int(table[list(subset)].nunique(axis=1).gt(1).sum()),
                "pearson_with_full": finite_or_none(np.corrcoef(matrix[rep][usable], rho_full[usable])[0, 1]),
                "spearman_with_full": finite_or_none(spearmanr(matrix[rep][usable], rho_full[usable]).statistic),
                "mean_abs_rho_difference": float(np.abs(matrix[rep][usable] - rho_full[usable]).mean()),
            })
        frequency_columns = {}
        for cutoff in args.rho_cutoffs:
            with np.errstate(invalid="ignore"):
                positive = finite & (matrix >= cutoff)
                negative = finite & (matrix <= -cutoff)
            rep_rows = []
            for rep, subset in enumerate(subsets):
                row = {
                    "group": group, "prevalence_cutoff": prevalence, "rho_cutoff": cutoff,
                    "common_n": n, "replicate": rep, "samples": ",".join(subset),
                }
                shared = dict(agreement[rep])
                row.update(replicate_metrics(
                    positive[rep], negative[rep], shared.pop("valid_otus"), i, j, len(identifiers)
                ))
                row.update(shared)
                rep_rows.append(row)
            replicate_rows.extend(rep_rows)

            # 按全样本网络的符号计算参照边在子集中的出现频率（符号一致才算）。
            frequency = np.where(
                rho_full > 0, positive.mean(axis=0), np.where(rho_full < 0, negative.mean(axis=0), 0.0)
            )
            opposite = np.where(
                rho_full > 0, negative.mean(axis=0), np.where(rho_full < 0, positive.mean(axis=0), 0.0)
            )
            frequency_columns[f"frequency_r{cutoff:g}"] = frequency
            reference_rho = np.abs(rho_full) >= cutoff
            reference_test = reference_rho & passes_test

            positive_float = positive.astype(np.float32)
            negative_float = negative.astype(np.float32)
            intersection = positive_float @ positive_float.T + negative_float @ negative_float.T
            sizes = np.diag(intersection)
            union = sizes[:, None] + sizes[None, :] - intersection
            with np.errstate(invalid="ignore", divide="ignore"):
                jaccard = intersection / union
            upper = np.triu_indices(len(subsets), k=1)
            jaccard_values = jaccard[upper]
            jaccard_values = jaccard_values[np.isfinite(jaccard_values)]

            frame = pd.DataFrame(rep_rows)
            summary = {
                "group": group, "prevalence_cutoff": prevalence, "rho_cutoff": cutoff,
                "common_n": n, "total_samples": len(samples),
                "is_full_sample": is_full, "n_subsets": len(subsets),
                "n_otus": len(identifiers),
                "subset_edges_definition": "|rho|>=cutoff；子集未运行零模型，不含显著性过滤",
            }
            for column in ("n_edges", "n_positive_edges", "n_negative_edges", "n_tested_otus",
                           "density", "mean_degree", "n_connected_otus", "largest_component_fraction",
                           "transitivity", "pearson_with_full", "spearman_with_full",
                           "mean_abs_rho_difference"):
                summary[f"{column}_mean"] = finite_or_none(frame[column].mean())
                summary[f"{column}_sd"] = finite_or_none(frame[column].std(ddof=1)) if len(frame) > 1 else None
            summary["pairwise_jaccard_mean"] = finite_or_none(jaccard_values.mean()) if jaccard_values.size else None
            summary["pairwise_jaccard_sd"] = finite_or_none(jaccard_values.std(ddof=1)) if jaccard_values.size > 1 else None
            for name, mask in ((f"reference_{args.edge_test}", reference_test), ("reference_rho_only", reference_rho)):
                count = int(mask.sum())
                summary[f"{name}_edges"] = count
                summary[f"{name}_recovery_mean"] = finite_or_none(frequency[mask].mean()) if count else None
                summary[f"{name}_stable_fraction"] = (
                    finite_or_none((frequency[mask] >= args.stable_fraction).mean()) if count else None
                )
                summary[f"{name}_sign_flip_mean"] = finite_or_none(opposite[mask].mean()) if count else None
            summary_rows.append(summary)
        # 边级结果：全样本 |rho| 达到最低阈值的 OTU 对。
        keep = np.abs(rho_full) >= lowest
        edge_table = pairs.loc[keep, ["source", "target", "rho", "p", "q_BH"]].copy()
        edge_table.insert(0, "common_n", n)
        for column, values in frequency_columns.items():
            edge_table[column] = values[keep]
        output = scenario / "stability"
        output.mkdir(exist_ok=True)
        edge_table.to_csv(output / f"edge_selection_frequency_n{n}.csv.gz", index=False, float_format="%.6g")
        log(f"{group} {tag}: n={n} 稳定性统计完成。")
    output = scenario / "stability"
    output.mkdir(exist_ok=True)
    pd.DataFrame(replicate_rows).to_csv(output / "stability_replicates.tsv", sep="\t", index=False)
    pd.DataFrame(summary_rows).to_csv(output / f"stability_summary_{edge_label(args)}.tsv", sep="\t", index=False)


# ---------------------------------------------------------------------------
# summary：汇总表
# ---------------------------------------------------------------------------

def prevalence_overlap(group, args):
    rows = []
    scenarios = ready_scenarios(group, args)
    for (p_a, tag_a, dir_a, qc_a), (p_b, tag_b, dir_b, qc_b) in itertools.combinations(scenarios, 2):
        if not ((dir_a / "all_pairs.csv.gz").exists() and (dir_b / "all_pairs.csv.gz").exists()):
            continue
        columns = ["source", "target", "rho", "p", "q_BH"]
        dtype = {"source": str, "target": str}
        a = pd.read_csv(dir_a / "all_pairs.csv.gz", usecols=columns, dtype=dtype)
        b = pd.read_csv(dir_b / "all_pairs.csv.gz", usecols=columns, dtype=dtype)
        merged = a.merge(b, on=["source", "target"], suffixes=("_a", "_b"))
        correlation = spearmanr(merged.rho_a, merged.rho_b).statistic if len(merged) > 2 else float("nan")
        for cutoff in args.rho_cutoffs:
            def signed_edges(frame):
                chosen = frame.loc[(frame.rho.abs() >= cutoff) & passes_edge_test(frame, args)]
                return set(zip(chosen.source, chosen.target, chosen.rho > 0))
            edges_a, edges_b = signed_edges(a), signed_edges(b)
            union = edges_a | edges_b
            rows.append({
                "group": group, "prevalence_a": p_a, "prevalence_b": p_b, "rho_cutoff": cutoff,
                "same_inference": qc_a["inference_id"] == qc_b["inference_id"],
                "edges_a": len(edges_a), "edges_b": len(edges_b),
                "shared_signed_edges": len(edges_a & edges_b),
                "edge_jaccard": len(edges_a & edges_b) / len(union) if union else None,
                "shared_tested_pairs": len(merged),
                "spearman_rho_shared_pairs": finite_or_none(correlation),
            })
    return rows


def write_summaries(groups, args):
    label = edge_label(args)
    output = args.outdir / f"summary_{label}"
    output.mkdir(exist_ok=True)

    def concatenate(paths, destination):
        frames = [pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False) for path in paths if path.exists()]
        if frames:
            pd.concat(frames, ignore_index=True).to_csv(output / destination, sep="\t", index=False)

    ordered = sorted(groups, key=lambda name: int(name[1:]))
    concatenate([args.outdir / g / "prevalence_sensitivity.tsv" for g in ordered], "filter_sensitivity.tsv")
    concatenate([args.outdir / g / "prevalence_sample_retention.tsv" for g in ordered], "sample_retention_by_prevalence.tsv")
    tags = [scenario_tag(p) for p in args.prevalence_levels]
    concatenate([args.outdir / g / t / f"network_metrics_{label}.tsv" for g in ordered for t in tags], "network_metrics_prevalence_rho.tsv")
    concatenate([args.outdir / g / t / "stability" / f"stability_summary_{label}.tsv" for g in ordered for t in tags], "stability_common_n.tsv")
    concatenate([args.outdir / g / t / "stability" / "stability_replicates.tsv" for g in ordered for t in tags], "stability_common_n_replicates.tsv")
    overlap = [row for g in ordered for row in prevalence_overlap(g, args)]
    if overlap:
        pd.DataFrame(overlap).to_csv(output / "prevalence_edge_overlap.tsv", sep="\t", index=False)
    log(f"汇总表已写入 {output}")


# ---------------------------------------------------------------------------
# 主流程
# ---------------------------------------------------------------------------

def parse_list(text, kind):
    values = [kind(value) for value in text.split(",") if value.strip()]
    if not values or len(set(values)) != len(values):
        raise argparse.ArgumentTypeError(f"列表不能为空或含重复值：{text}")
    return sorted(values)


def build_parser():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input-dir", type=Path, default=Path("00-splitGP"))
    parser.add_argument("--outdir", type=Path, default=Path("SparCC_results"))
    parser.add_argument("--scratch-dir", type=Path, default=Path("~/sparcc_scratch"),
                        help="零模型与子集中间文件目录，建议放在 WSL ext4 上")
    parser.add_argument("--stage", choices=["prepare", "infer", "network", "stability", "summary", "all"], default="all")
    parser.add_argument("--groups", type=lambda text: text.split(","), default=None, help="逗号分隔，如 D7,D6；默认全部")
    parser.add_argument("--edge-test", choices=["p", "q"], default="p",
                        help="选边的显著性条件：p 为原始 p <= --p-cutoff；q 为 BH q <= --q-cutoff")
    parser.add_argument("--fastspar-dir", type=Path, default=None, help="可选：FastSpar 程序所在目录")
    for name, default in DEFAULTS.items():
        parser.add_argument("--" + name.replace("_", "-"), type=type(default), default=default)
    parser.add_argument("--prevalence-levels", type=lambda t: parse_list(t, float), default=parse_list(LIST_DEFAULTS["prevalence_levels"], float))
    parser.add_argument("--rho-cutoffs", type=lambda t: parse_list(t, float), default=parse_list(LIST_DEFAULTS["rho_cutoffs"], float))
    parser.add_argument("--common-n", type=lambda t: parse_list(t, int), default=parse_list(LIST_DEFAULTS["common_n"], int))
    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    for name in ("mean_relative", "exclusion_threshold", "q_cutoff", "p_cutoff", "stable_fraction"):
        if not 0 <= getattr(args, name) <= 1:
            parser.error(f"--{name.replace('_', '-')} 必须在 [0, 1]。")
    for name in ("prevalence_levels", "rho_cutoffs"):
        if not all(0 <= value <= 1 for value in getattr(args, name)):
            parser.error(f"--{name.replace('_', '-')} 必须在 [0, 1]。")
    if min(args.common_n) < 4:
        parser.error("--common-n 不应小于 4。")
    for name in ("min_detected_samples", "null_reps", "iterations", "jobs", "threads", "stability_reps"):
        if getattr(args, name) < 1:
            parser.error(f"--{name.replace('_', '-')} 必须为正整数。")
    limit = args.seed + max(args.null_reps + 2, max(args.common_n) * 10000 + args.stability_reps)
    if args.exclude_iterations < 0 or args.seed < 0 or limit > 99999999:
        parser.error("排除迭代次数/seed 不合法，或 seed 超过兼容范围。")
    args.input_dir = args.input_dir.expanduser().resolve()
    args.outdir = args.outdir.expanduser().resolve()
    args.scratch_dir = args.scratch_dir.expanduser().resolve()
    if args.fastspar_dir:
        args.fastspar_dir = args.fastspar_dir.expanduser().resolve()

    groups = discover_groups(args)
    check_manifest(args, groups)
    binaries = {name: find_binary(name, args) for name in ("fastspar", "fastspar_bootstrap", "fastspar_pvalues")}
    versions = {}
    for name, executable in binaries.items():
        result = subprocess.run([executable, "--version"], capture_output=True, text=True, stdin=subprocess.DEVNULL)
        versions[name] = (result.stdout + result.stderr).strip()

    failures = []

    def attempt(label, function, *parameters):
        # 一个方案失败不中断其他方案；结束时统一报告并以非零状态退出。
        try:
            function(*parameters)
        except (ValueError, RuntimeError, OSError, KeyError, nx.NetworkXException) as error:
            log(f"失败：{label}：{error}")
            traceback.print_exc(file=sys.stdout)
            failures.append({"step": label, "error": str(error)})

    def wanted(stage):
        return args.stage in (stage, "all")

    log(f"分组顺序：{list(groups)}；参数："
        f"prevalence={args.prevalence_levels} rho={args.rho_cutoffs} edge_test={edge_label(args)} "
        f"common_n={args.common_n} "
        f"iterations={args.iterations} null_reps={args.null_reps} jobs={args.jobs} "
        f"stability_reps={args.stability_reps}")
    if wanted("prepare"):
        for group, path in groups.items():
            attempt(f"{group} prepare", prepare_group, group, path, args)
    # 先完成全部分组的全样本推断，再做耗时相对独立的稳定性分析。
    for group in groups:
        for prevalence, tag, scenario, qc in ready_scenarios(group, args):
            if wanted("infer"):
                attempt(f"{group} {tag} infer", infer_scenario, group, tag, scenario, qc, args, binaries, versions)
            if wanted("network"):
                attempt(f"{group} {tag} network", network_scenario, group, tag, scenario, qc, prevalence, args)
    if wanted("stability"):
        for group in groups:
            for prevalence, tag, scenario, qc in ready_scenarios(group, args):
                attempt(f"{group} {tag} stability", stability_scenario, group, tag, scenario, qc, prevalence, args, binaries["fastspar"])
    if wanted("summary"):
        attempt("summary", write_summaries, groups, args)
    if failures:
        pd.DataFrame(failures).to_csv(args.outdir / "failed_steps.tsv", sep="\t", index=False)
        raise RuntimeError(f"{len(failures)} 个步骤失败，详见 {args.outdir / 'failed_steps.tsv'}；修复后用相同参数重跑可续跑。")
    (args.outdir / "failed_steps.tsv").unlink(missing_ok=True)
    log("全部完成。")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, FileNotFoundError, FileExistsError, RuntimeError, KeyError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)
