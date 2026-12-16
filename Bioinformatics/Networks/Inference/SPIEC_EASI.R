#!/usr/bin/env Rscript
# =============================================================================
# SPIEC-EASI (MB + StARS) 多分组网络分析与三类敏感性分析
#
# 输入：00-splitGP/04-D*_otusDF.txt（制表符分割；首列 OTU ID，其余列为样本的整数计数）
# 分组：D0(n=14) D1(n=14) D3(n=20) D5(n=20) D6(n=40) D7(n=40)
#
# 三类分析：
#   1) 选模阈值敏感性 ：StARS thresh = 0.01 / 0.025 / 0.05
#   2) 筛选条件敏感性 ：prevalence = 20% / 30% / 50% / 70%
#      1)、2) 在每组全部样本上做全因子组合：6 组 x 4 prevalence x 3 thresh = 72 个网络
#   3) 样本重采样稳定性：common-n，n = 8 / 10 / 12 / 14
#      每组无放回抽取 n 个样本（重复 common_n_reps 次），在抽到的样本内重新过滤并完整重跑流程；
#      使用基线 prevalence（common_n_prevalence），同样输出 3 个 thresh 下的网络。
#
# 方法要点（修改时不要破坏）：
#   - SpiecEasi 内部执行 “计数 + 1 -> 按样本 CLR”，这里绝不能重复做伪计数或 CLR。
#   - StARS thresh 是不稳定性阈值，不是 p 值或 FDR；不额外设相关系数/系数/频率截断。
#   - MB 系数描述的是拟合邻域，不等于生态互作强度。
#   - 本工作流只输出数值统计、数据表和模型对象，不绘图。
# =============================================================================

script_directory <- function() {
    paths <- unlist(lapply(sys.frames(), function(fr) fr$ofile), use.names = FALSE)
    if (length(paths)) {
        return(dirname(normalizePath(tail(paths, 1), mustWork = TRUE)))
    }
    arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    if (length(arg)) {
        path <- sub("^--file=", "", arg[1])
        if (path != "-" && file.exists(path))
            return(dirname(normalizePath(path, mustWork = TRUE)))
    }
    getwd()
}
SCRIPT_DIR <- script_directory()

# 让底层数值库保持单线程，保证总占用就是 ncores 个进程（子进程会继承该环境变量）。
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

# ------------------------- 用户可修改的参数 ----------------------------------
CONFIG <- list(
    input_dir = file.path(SCRIPT_DIR, "00-splitGP"),
    input_pattern = "04-%s_otusDF.txt",           # %s 由分组名替换
    out = file.path(SCRIPT_DIR, "SPIEC_EASI_results"),
    groups = c("D0", "D1", "D3", "D5", "D6", "D7"),
    analysis = "all",                             # all / full_sample / common_n

    # --- 三类敏感性分析的设置 ---
    thresh_grid = c(0.01, 0.025, 0.05),           # 选模阈值（pulsar 原生尺度，见 audit_stars）
    prevalence_grid = c(0.20, 0.30, 0.50, 0.70),  # 筛选条件
    common_n = c(8L, 10L, 12L, 14L),              # 重采样的共同样本量
    common_n_reps = 30L,                          # 每个 组 x n 的抽样次数（需求未指定，这里是默认值）
    common_n_prevalence = 0.20,                   # common-n 使用的基线 prevalence

    # --- 固定的过滤条件 ---
    # 原脚本 min_detected = 5。改为 1 使其不起作用，否则 n=14/20 时 20% 实际变成 36%/25%，
    # n=8 时任何 prevalence 都至少变成 62.5%，prevalence 与 common-n 分析都会失真。
    min_detected = 1L,
    # 平均相对丰度下限（原脚本取值）。分母是输入表中每个样本的总计数；
    # 注意 04-D* 表已按组做过 >=20% prevalence 过滤，所以不是原始全 OTU 表的总计数。
    # 设为 0 则只按 prevalence 过滤（命令行 --mean-relative 0）。
    mean_relative = 1e-4,

    # --- SPIEC-EASI / StARS 设置（沿用原脚本）---
    nlambda = 50L,
    lambda_min_ratio = 0.01,
    rep_num = 100L,
    subsample_ratio = 0.8,      # 无放回子抽样；n=40 时 32 个样本，n=8 时 6 个样本
    seed = 20261105L,
    ncores = 10L,

    save_full_model = TRUE,     # 全样本拟合是否保存 model.rds（common-n 拟合不保存）
    resume = FALSE              # TRUE：跳过已完成的任务，可在中断后续跑
)
# -----------------------------------------------------------------------------

print_help <- function() {
    cat(paste(
        "SPIEC-EASI (MB + StARS): threshold, prevalence and common-n sensitivity analyses",
        "Run: Rscript SPIEC_EASI.R [options]",
        "",
        "--input-dir DIRECTORY       Folder with the group OTU tables",
        "--out DIRECTORY             Result directory",
        "--groups D0,D1,...          Groups to analyse",
        "--analysis NAME             all | full_sample | common_n (default all)",
        "--thresh A,B,C              StARS thresholds (default 0.01,0.025,0.05)",
        "--prevalence A,B,C          Prevalence levels (default 0.2,0.3,0.5,0.7)",
        "--common-n A,B,C            Common sample sizes (default 8,10,12,14)",
        "--common-n-reps INTEGER     Draws per group x n (default 30)",
        "--common-n-prevalence NUM   Baseline prevalence for common-n (default 0.2)",
        "--mean-relative NUMBER      Mean relative abundance floor (default 1e-4; 0 disables)",
        "--min-detected INTEGER      Minimum detected samples (default 1, i.e. disabled)",
        "--rep-num INTEGER           StARS subsamples (default 100)",
        "--ncores INTEGER            Total worker processes (default 10)",
        "--nlambda INTEGER           Lambda path length (default 50)",
        "--lambda-min-ratio NUMBER   Minimum/maximum lambda (default 0.01)",
        "--seed INTEGER              Random seed (default 20261105)",
        "--resume                    Continue an interrupted run in --out",
        "--help                      Show help without loading packages",
        "",
        "Parallelism: full-sample fits run one at a time with ncores StARS workers;",
        "common-n fits run ncores at a time with one StARS worker each.",
        "StARS is not p/FDR testing; no correlation cutoff is applied.",
        sep = "\n"
    ), "\n")
}

# 解析命令行参数；支持 --key value 和 --key=value 两种写法
parse_arguments <- function(cfg, args) {
    mapping <- c("input-dir" = "input_dir", "out" = "out", "groups" = "groups",
                 "analysis" = "analysis", "thresh" = "thresh_grid",
                 "prevalence" = "prevalence_grid", "common-n" = "common_n",
                 "common-n-reps" = "common_n_reps",
                 "common-n-prevalence" = "common_n_prevalence",
                 "mean-relative" = "mean_relative", "min-detected" = "min_detected",
                 "rep-num" = "rep_num", "ncores" = "ncores", "nlambda" = "nlambda",
                 "lambda-min-ratio" = "lambda_min_ratio", "seed" = "seed")
    text_keys <- c("input_dir", "out", "analysis")
    i <- 1L
    while (i <= length(args)) {
        arg <- args[i]
        if (!startsWith(arg, "--")) stop("Unexpected argument: ", arg, call. = FALSE)
        if (arg == "--resume") {
            cfg$resume <- TRUE
            i <- i + 1L
            next
        }
        if (grepl("=", arg, fixed = TRUE)) {
            key <- sub("=.*$", "", substring(arg, 3))
            value <- sub("^[^=]*=", "", arg)
        } else {
            key <- substring(arg, 3)
            i <- i + 1L
            if (i > length(args)) stop("Missing value for --", key, call. = FALSE)
            value <- args[i]
        }
        if (!key %in% names(mapping)) stop("Unknown option: --", key, call. = FALSE)
        target <- unname(mapping[key])
        pieces <- strsplit(value, ",", fixed = TRUE)[[1]]
        cfg[[target]] <- if (target %in% text_keys) value else
            if (target == "groups") pieces else suppressWarnings(as.numeric(pieces))
        i <- i + 1L
    }
    cfg
}

write_tsv <- function(x, path) {
    write.table(x, file = path, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}
write_matrix <- function(x, path, id = "OTU_ID") {
    ans <- data.frame(ID = rownames(x), x, check.names = FALSE)
    names(ans)[1] <- id
    write_tsv(ans, path)
}
# 全样本网络的 p x p 矩阵较大，用 gzip 压缩保存
write_matrix_gz <- function(x, path, id = "OTU_ID") {
    con <- gzfile(path, "wt")
    on.exit(close(con))
    ans <- data.frame(ID = rownames(x), x, check.names = FALSE)
    names(ans)[1] <- id
    write.table(ans, file = con, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}
write_json <- function(x, path) {
    jsonlite::write_json(x, path, pretty = TRUE, auto_unbox = TRUE,
                        digits = NA, na = "null", null = "null")
}
utc_now <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
group_input_path <- function(cfg, group) file.path(cfg$input_dir, sprintf(cfg$input_pattern, group))

validate_config <- function(cfg) {
    for (key in c("rep_num", "ncores", "nlambda", "min_detected", "seed", "common_n_reps")) {
        x <- cfg[[key]]
        lower <- if (key == "seed") 0 else if (key %in% c("rep_num", "nlambda")) 2 else 1
        if (length(x) != 1 || !is.finite(x) || x != round(x) ||
            x < lower || x > .Machine$integer.max) {
            stop("Invalid integer setting: ", key, call. = FALSE)
        }
    }
    for (key in c("mean_relative", "subsample_ratio", "lambda_min_ratio", "common_n_prevalence")) {
        x <- cfg[[key]]
        if (length(x) != 1 || !is.finite(x) || x < 0 || x > 1)
            stop("Setting must be a finite number in [0,1]: ", key, call. = FALSE)
    }
    for (key in c("thresh_grid", "prevalence_grid")) {
        x <- cfg[[key]]
        if (!length(x) || any(!is.finite(x)) || any(x <= 0 | x >= 1) || anyDuplicated(x))
            stop("Grid must hold distinct numbers in (0,1): ", key, call. = FALSE)
    }
    x <- cfg$common_n
    if (!length(x) || any(!is.finite(x)) || any(x != round(x)) || anyDuplicated(x))
        stop("common_n must hold distinct integers.", call. = FALSE)
    if (any(floor(x * cfg$subsample_ratio) < 3))
        stop("Fewer than three samples per StARS subsample at the smallest common n.", call. = FALSE)
    if (cfg$subsample_ratio <= 0 || cfg$subsample_ratio >= 1 ||
        cfg$lambda_min_ratio <= 0 || cfg$lambda_min_ratio >= 1)
        stop("Subsampling ratio and lambda ratio must be in (0,1).", call. = FALSE)
    if (!cfg$analysis %in% c("all", "full_sample", "common_n"))
        stop("--analysis must be all, full_sample or common_n.", call. = FALSE)
    # common-n 要和同一 prevalence 的全样本网络比较，所以基线必须在 prevalence 网格内
    if (cfg$analysis == "all" && !cfg$common_n_prevalence %in% cfg$prevalence_grid)
        stop("common_n_prevalence must be one of prevalence_grid.", call. = FALSE)
    missing_files <- Filter(function(g) !file.exists(group_input_path(cfg, g)), cfg$groups)
    if (length(missing_files))
        stop("Input table not found for: ", paste(missing_files, collapse = ", "), call. = FALSE)
    if (!nzchar(cfg$out)) stop("Output directory is empty.", call. = FALSE)
    invisible(TRUE)
}

read_counts <- function(path) {
    raw <- read.delim(path, header = TRUE, sep = "\t", row.names = NULL,
                      check.names = FALSE, stringsAsFactors = FALSE,
                      colClasses = "character", quote = "", comment.char = "",
                      fill = FALSE, blank.lines.skip = FALSE, na.strings = NULL)
    if (nrow(raw) < 4 || ncol(raw) < 4)
        stop("Need at least four OTUs and three samples.", call. = FALSE)
    ids <- raw[[1]]
    samples <- names(raw)[-1]
    bad_ids <- function(x) anyNA(x) || any(!nzchar(x)) || anyDuplicated(x) > 0 ||
        any(x != trimws(x)) || any(grepl("[\t\r\n]", x))
    if (bad_ids(ids)) stop("OTU IDs are empty, duplicated or contain whitespace.", call. = FALSE)
    if (bad_ids(samples)) stop("Sample IDs are empty, duplicated or contain whitespace.",
                              call. = FALSE)
    values <- suppressWarnings(as.numeric(as.matrix(raw[-1])))
    if (any(!is.finite(values))) stop("Counts contain missing/non-numeric/non-finite values.",
                                    call. = FALSE)
    if (any(values < 0) || any(values != round(values)))
        stop("Counts must be non-negative integers; relative abundance is not accepted.",
             call. = FALSE)
    if (any(values > 2^53 - 1)) stop("Counts exceed exact double-integer precision.",
                                   call. = FALSE)
    counts <- matrix(values, nrow = nrow(raw), ncol = ncol(raw) - 1,
                     dimnames = list(ids, samples))
    depth <- colSums(counts)
    if (any(!is.finite(depth)) || any(depth == 0))
        stop("All samples must have a positive, finite count total; no sample is removed.",
             call. = FALSE)
    counts
}

# 单个网络的拓扑统计（简单无向图）：
# 所有拓扑计算都忽略系数大小和正负号；系数只用于名称中明确标注的描述性强度统计。
# 孤立节点保留在全网络指标中，但不分配 Louvain 模块。
compute_network_metrics <- function(g, nodes, edges, seed, resolution = 1) {
    if (igraph::is_directed(g) || !igraph::is_simple(g))
        stop("Metrics require a simple undirected graph.", call. = FALSE)
    n <- igraph::vcount(g)
    m <- igraph::ecount(g)
    if (n < 1) stop("Metrics require at least one retained OTU.", call. = FALSE)
    if (nrow(edges) != m || anyDuplicated(nodes$name) ||
        !setequal(nodes$name, igraph::V(g)$name))
        stop("Node/edge tables do not match the selected graph.", call. = FALSE)
    nodes <- nodes[match(igraph::V(g)$name, nodes$name), , drop = FALSE]
    rownames(nodes) <- NULL
    from <- match(edges$source, nodes$name)
    to <- match(edges$target, nodes$name)
    if (anyNA(from) || anyNA(to) ||
        any(!edges$sign %in% c("positive", "negative", "ambiguous")))
        stop("Invalid edge endpoints or coefficient-sign labels.", call. = FALSE)
    if ("weight" %in% igraph::edge_attr_names(g))
        g <- igraph::delete_edge_attr(g, "weight")
    finite_or_na <- function(x) if (length(x) == 1 && is.finite(x))
        as.numeric(x) else NA_real_
    mean_or_na <- function(x) if (length(x)) mean(x) else NA_real_
    median_or_na <- function(x) if (length(x)) median(x) else NA_real_
    fraction <- function(a, b) if (b > 0) a / b else NA_real_
    incident_sum <- function(w, use = rep(TRUE, m)) {
        ans <- numeric(n)
        if (any(use)) {
            sums <- rowsum(c(w[use], w[use]),
                           group = c(from[use], to[use]), reorder = FALSE)
            ans[as.integer(rownames(sums))] <- sums[, 1]
        }
        ans
    }

    degree <- as.integer(igraph::degree(g, loops = FALSE))
    comp <- igraph::components(g)
    nodes$degree <- degree
    nodes$degree_normalized <- if (n > 1) degree / (n - 1) else NA_real_
    nodes$component <- as.integer(comp$membership)
    nodes$isolated <- degree == 0
    for (label in c("positive", "negative", "ambiguous")) {
        use <- edges$sign == label
        nodes[[paste0(label, "_degree")]] <-
            tabulate(c(from[use], to[use]), nbins = n)
        nodes[[paste0(label, "_abs_beta_strength")]] <-
            incident_sum(abs(edges$beta), use)
    }
    nodes$abs_beta_strength <- incident_sum(abs(edges$beta))
    nodes$betweenness_raw <- as.numeric(igraph::betweenness(
        g, directed = FALSE, weights = NA, normalized = FALSE))
    nodes$betweenness_normalized <- if (n > 2)
        nodes$betweenness_raw / choose(n - 1, 2) else NA_real_
    distances <- igraph::distances(g, mode = "all", weights = NA)
    inverse_distances <- 1 / distances
    inverse_distances[!is.finite(inverse_distances)] <- 0
    diag(inverse_distances) <- 0
    nodes$harmonic_centrality_raw <- rowSums(inverse_distances)
    nodes$harmonic_centrality_normalized <- if (n > 1)
        nodes$harmonic_centrality_raw / (n - 1) else NA_real_
    local_clustering <- as.numeric(igraph::transitivity(
        g, type = "local", isolates = "NaN"))
    local_clustering[!is.finite(local_clustering)] <- NA_real_
    nodes$local_clustering <- local_clustering
    nodes$coreness <- as.integer(igraph::coreness(g, mode = "all"))
    triangles_per_node <- as.numeric(igraph::count_triangles(g))
    nodes$triangle_count <- triangles_per_node

    # Community detection uses the same binary graph, excluding isolated nodes.
    # Isolates have no module assignment; they remain in all whole-network metrics.
    nodes$module <- rep(NA_integer_, n)
    active <- which(degree > 0)
    modularity <- NA_real_
    if (m > 0) {
        active_graph <- igraph::induced_subgraph(g, active)
        set.seed(seed)
        communities <- igraph::cluster_louvain(
            active_graph, weights = NA, resolution = resolution)
        membership <- as.integer(igraph::membership(communities))
        modularity <- as.numeric(igraph::modularity(
            active_graph, membership, weights = NA,
            resolution = resolution, directed = FALSE))
        # Stable labels: larger modules first, then first OTU in input order.
        groups <- split(seq_along(active), membership)
        order_modules <- order(-lengths(groups),
                               vapply(groups, function(ix) min(active[ix]), integer(1)))
        map <- setNames(seq_along(order_modules), names(groups)[order_modules])
        nodes$module[active] <- as.integer(map[as.character(membership)])
    }
    module_ids <- sort(unique(nodes$module[!is.na(nodes$module)]))
    adjacency <- as.matrix(igraph::as_adjacency_matrix(g, sparse = FALSE))
    nodes$within_module_degree <- rep(NA_integer_, n)
    nodes$within_module_degree_z <- rep(NA_real_, n)
    nodes$participation_coefficient <- rep(NA_real_, n)
    if (length(module_ids)) {
        by_module <- vapply(module_ids, function(id)
            rowSums(adjacency[, which(nodes$module == id), drop = FALSE]), numeric(n))
        nodes$participation_coefficient[active] <-
            1 - rowSums(sweep(by_module[active, , drop = FALSE],
                             1, degree[active], "/")^2)
        for (id in module_ids) {
            ix <- which(nodes$module == id)
            internal_degree <- rowSums(adjacency[ix, ix, drop = FALSE])
            nodes$within_module_degree[ix] <- as.integer(internal_degree)
            population_sd <- sqrt(mean((internal_degree - mean(internal_degree))^2))
            if (population_sd > 0)
                nodes$within_module_degree_z[ix] <-
                    (internal_degree - mean(internal_degree)) / population_sd
        }
    }

    component_metrics <- do.call(rbind, lapply(seq_len(comp$no), function(id) {
        ix <- which(comp$membership == id)
        cn <- length(ix)
        use <- from %in% ix
        cm <- sum(use)
        sub_d <- distances[ix, ix, drop = FALSE]
        pair_d <- sub_d[upper.tri(sub_d)]
        triplets <- sum(degree[ix] * (degree[ix] - 1) / 2)
        triangles <- sum(triangles_per_node[ix]) / 3
        data.frame(
            component = id, n_nodes = cn, n_edges = cm,
            node_fraction = cn / n,
            positive_edges = sum(edges$sign[use] == "positive"),
            negative_edges = sum(edges$sign[use] == "negative"),
            ambiguous_edges = sum(edges$sign[use] == "ambiguous"),
            density = fraction(cm, choose(cn, 2)),
            mean_degree = mean(degree[ix]),
            triangle_count = triangles, connected_triplets_count = triplets,
            global_transitivity = fraction(3 * triangles, triplets),
            mean_shortest_path = mean_or_na(pair_d),
            diameter = if (length(pair_d)) max(pair_d) else 0,
            stringsAsFactors = FALSE
        )
    }))
    lcc_id <- which.max(comp$csize)
    component_metrics$is_selected_largest_component <-
        component_metrics$component == lcc_id
    lcc <- component_metrics[component_metrics$component == lcc_id, , drop = FALSE]

    module_metrics <- data.frame(
        module = integer(), n_nodes = integer(), internal_edges = integer(),
        boundary_edges = integer(), internal_positive_edges = integer(),
        internal_negative_edges = integer(), internal_ambiguous_edges = integer(),
        internal_density = numeric(), mean_total_degree = numeric(),
        mean_within_module_degree = numeric(), modularity_contribution = numeric(),
        component_ids = character(), stringsAsFactors = FALSE
    )
    for (id in module_ids) {
        ix <- which(nodes$module == id)
        left <- from %in% ix
        right <- to %in% ix
        internal <- left & right
        module_metrics <- rbind(module_metrics, data.frame(
            module = id, n_nodes = length(ix), internal_edges = sum(internal),
            boundary_edges = sum(xor(left, right)),
            internal_positive_edges = sum(internal & edges$sign == "positive"),
            internal_negative_edges = sum(internal & edges$sign == "negative"),
            internal_ambiguous_edges = sum(internal & edges$sign == "ambiguous"),
            internal_density = fraction(sum(internal), choose(length(ix), 2)),
            mean_total_degree = mean(degree[ix]),
            mean_within_module_degree = mean(nodes$within_module_degree[ix]),
            modularity_contribution = sum(internal) / m -
                resolution * (sum(degree[ix]) / (2 * m))^2,
            component_ids = paste(sort(unique(nodes$component[ix])), collapse = ";"),
            stringsAsFactors = FALSE
        ))
    }
    degree_distribution <- data.frame(degree = seq.int(0L, max(degree)))
    degree_distribution$node_count <- tabulate(degree + 1L,
                                               nbins = nrow(degree_distribution))
    degree_distribution$proportion <- degree_distribution$node_count / n

    pair_distances <- distances[upper.tri(distances)]
    reachable <- is.finite(pair_distances)
    possible_pairs <- choose(n, 2)
    triangle_count <- sum(triangles_per_node) / 3
    triplets <- sum(degree * (degree - 1) / 2)
    clustering_zero <- local_clustering
    clustering_zero[is.na(clustering_zero)] <- 0
    signed_counts <- table(factor(edges$sign,
                                  levels = c("positive", "negative", "ambiguous")))
    values <- c(
        n_nodes = n, n_edges = m, nodes_with_edges = sum(degree > 0),
        isolated_nodes = sum(degree == 0),
        positive_edges = unname(signed_counts["positive"]),
        negative_edges = unname(signed_counts["negative"]),
        ambiguous_edges = unname(signed_counts["ambiguous"]),
        positive_edge_fraction = fraction(signed_counts["positive"], m),
        negative_edge_fraction = fraction(signed_counts["negative"], m),
        ambiguous_edge_fraction = fraction(signed_counts["ambiguous"], m),
        density = fraction(m, possible_pairs),
        mean_degree = mean(degree), median_degree = median(degree), max_degree = max(degree),
        n_components = comp$no, n_nontrivial_components = sum(comp$csize > 1),
        largest_component_id = lcc_id,
        largest_component_nodes = lcc$n_nodes, largest_component_edges = lcc$n_edges,
        largest_component_fraction = lcc$n_nodes / n,
        largest_component_ties = sum(comp$csize == max(comp$csize)),
        triangle_count = triangle_count, connected_triplets_count = triplets,
        global_transitivity = fraction(3 * triangle_count, triplets),
        mean_local_clustering_degree_ge_2 = mean_or_na(local_clustering[degree >= 2]),
        mean_local_clustering_all_zero = mean(clustering_zero),
        n_clustering_eligible_nodes = sum(degree >= 2),
        reachable_pairs = sum(reachable), possible_pairs = possible_pairs,
        reachable_pair_fraction = fraction(sum(reachable), possible_pairs),
        mean_shortest_path_reachable_pairs = mean_or_na(pair_distances[reachable]),
        mean_shortest_path_all_pairs = if (length(pair_distances) && all(reachable))
            mean(pair_distances) else NA_real_,
        mean_shortest_path_lcc = lcc$mean_shortest_path,
        diameter_lcc = lcc$diameter,
        global_efficiency = if (possible_pairs > 0)
            sum(inverse_distances[upper.tri(inverse_distances)]) / possible_pairs else NA_real_,
        degree_assortativity = finite_or_na(suppressWarnings(
            igraph::assortativity_degree(g, directed = FALSE))),
        louvain_modules_nonisolated = length(module_ids),
        louvain_modularity = modularity,
        louvain_resolution = resolution, louvain_seed = seed,
        mean_abs_beta = mean_or_na(abs(edges$beta)),
        median_abs_beta = median_or_na(abs(edges$beta)),
        sum_abs_beta = sum(abs(edges$beta)),
        sum_positive_abs_beta = sum(abs(edges$beta[edges$sign == "positive"])),
        sum_negative_abs_beta = sum(abs(edges$beta[edges$sign == "negative"])),
        sum_ambiguous_abs_beta = sum(abs(edges$beta[edges$sign == "ambiguous"])),
        mean_positive_abs_beta = mean_or_na(abs(edges$beta[edges$sign == "positive"])),
        mean_negative_abs_beta = mean_or_na(abs(edges$beta[edges$sign == "negative"])),
        mean_edge_selection_frequency = mean_or_na(edges$selection_frequency),
        min_edge_selection_frequency = if (m) min(edges$selection_frequency) else NA_real_,
        median_edge_selection_frequency = median_or_na(edges$selection_frequency),
        max_edge_selection_frequency = if (m) max(edges$selection_frequency) else NA_real_
    )
    # Drop any names inherited from one-element table subsets.
    names(values) <- sub("\\.(positive|negative|ambiguous)$", "", names(values))
    definitions <- c(
        n_nodes = "All retained OTUs, including isolated nodes.",
        n_edges = "Unique selected undirected edges; no self-loops.",
        nodes_with_edges = "Nodes with degree greater than zero.",
        isolated_nodes = "Nodes with degree zero.",
        positive_edges = "Edges whose unambiguous MB coefficient sign is positive.",
        negative_edges = "Edges whose unambiguous MB coefficient sign is negative.",
        ambiguous_edges = "Edges with conflicting directional signs or zero symmetric coefficient.",
        positive_edge_fraction = "Positive edges divided by all selected edges, including ambiguous edges.",
        negative_edge_fraction = "Negative edges divided by all selected edges, including ambiguous edges.",
        ambiguous_edge_fraction = "Ambiguous edges divided by all selected edges.",
        density = "Undirected connectance: n_edges / choose(n_nodes,2); includes isolated nodes.",
        mean_degree = "Mean degree over all retained nodes: 2*n_edges/n_nodes.",
        median_degree = "Median degree over all retained nodes.",
        max_degree = "Maximum node degree.",
        n_components = "Number of connected components, including singleton isolates.",
        n_nontrivial_components = "Number of connected components containing at least two nodes.",
        largest_component_id = "Selected largest-component ID; ties use the first component in input order.",
        largest_component_nodes = "Number of nodes in the selected largest connected component (LCC).",
        largest_component_edges = "Number of edges in the selected LCC.",
        largest_component_fraction = "LCC nodes divided by all retained nodes.",
        largest_component_ties = "Number of connected components tied for largest size.",
        triangle_count = "Number of unique triangles; sum of node triangle counts divided by three.",
        connected_triplets_count = "Sum over nodes of choose(degree,2); each center defines a triplet.",
        global_transitivity = "3*triangle_count / connected_triplets_count.",
        mean_local_clustering_degree_ge_2 = "Mean local clustering over nodes with degree at least two.",
        mean_local_clustering_all_zero = "Mean local clustering over all nodes, assigning zero to degree<2 nodes.",
        n_clustering_eligible_nodes = "Number of nodes with degree at least two.",
        reachable_pairs = "Number of distinct unordered node pairs with a finite path.",
        possible_pairs = "All distinct unordered retained-node pairs: choose(n_nodes,2).",
        reachable_pair_fraction = "Reachable unordered pairs / all possible unordered pairs.",
        mean_shortest_path_reachable_pairs = "Mean hop distance over reachable unordered pairs across all components.",
        mean_shortest_path_all_pairs = "Mean hop distance over all distinct unordered pairs, only if connected.",
        mean_shortest_path_lcc = "Mean hop distance between distinct unordered pairs in the selected LCC.",
        diameter_lcc = "Largest hop distance within the selected LCC; zero for a singleton.",
        global_efficiency = "Mean of 1/d over all unordered pairs; disconnected pairs contribute zero.",
        degree_assortativity = "Pearson assortativity of endpoint degrees in the unweighted undirected graph.",
        louvain_modules_nonisolated = "Louvain modules among nodes with degree>0; isolates are unassigned.",
        louvain_modularity = "Unsigned unweighted Louvain modularity Q; isolated nodes have zero contribution.",
        louvain_resolution = "Resolution parameter used for Louvain modularity.",
        louvain_seed = "Random seed set immediately before Louvain community detection.",
        mean_abs_beta = "Mean absolute symmetric MB coefficient over selected edges.",
        median_abs_beta = "Median absolute symmetric MB coefficient over selected edges.",
        sum_abs_beta = "Sum of absolute symmetric MB coefficients, counting each edge once.",
        sum_positive_abs_beta = "Sum of absolute coefficients over positive edges.",
        sum_negative_abs_beta = "Sum of absolute coefficients over negative edges.",
        sum_ambiguous_abs_beta = "Sum of absolute coefficients over ambiguous edges.",
        mean_positive_abs_beta = "Mean absolute coefficient over positive edges.",
        mean_negative_abs_beta = "Mean absolute coefficient over negative edges.",
        mean_edge_selection_frequency = "Mean subsampling selection frequency over final selected edges.",
        min_edge_selection_frequency = "Minimum subsampling selection frequency over final selected edges.",
        median_edge_selection_frequency = "Median subsampling selection frequency over final selected edges.",
        max_edge_selection_frequency = "Maximum subsampling selection frequency over final selected edges."
    )
    if (!identical(names(values), names(definitions)))
        stop("Metric values and definitions do not align.", call. = FALSE)
    network_metrics <- data.frame(
        metric = names(values), value = as.numeric(values),
        definition = unname(definitions),
        weighting = "Binary undirected topology; coefficient signs and magnitudes ignored.",
        na_rule = "Defined for every accepted graph.", stringsAsFactors = FALSE
    )
    coeff <- grepl("beta", network_metrics$metric)
    freq <- grepl("edge_selection_frequency", network_metrics$metric)
    signed <- network_metrics$metric %in% c(
        "positive_edges", "negative_edges", "ambiguous_edges",
        "positive_edge_fraction", "negative_edge_fraction", "ambiguous_edge_fraction")
    network_metrics$weighting[signed] <- "Selected edges counted once; coefficient sign labels used descriptively."
    network_metrics$weighting[coeff] <- "Descriptive MB coefficients only; not distances or dynamical strengths."
    network_metrics$weighting[freq] <- "Descriptive subsampling frequencies over selected edges."
    set_na_rule <- function(ids, rule) {
        network_metrics$na_rule[network_metrics$metric %in% ids] <<- rule
    }
    set_na_rule(c("positive_edge_fraction", "negative_edge_fraction", "ambiguous_edge_fraction",
                  "mean_abs_beta", "median_abs_beta", names(values)[freq]), "NA if no selected edges.")
    set_na_rule(c("density", "reachable_pair_fraction", "global_efficiency"), "NA if fewer than two nodes.")
    set_na_rule("global_transitivity", "NA if there are no connected triplets.")
    set_na_rule("mean_local_clustering_degree_ge_2", "NA if no node has degree at least two.")
    set_na_rule("mean_shortest_path_reachable_pairs", "NA if no distinct node pair is reachable.")
    set_na_rule("mean_shortest_path_all_pairs", "NA if fewer than two nodes or any pair is disconnected.")
    set_na_rule("mean_shortest_path_lcc", "NA if the selected LCC is a singleton.")
    set_na_rule("degree_assortativity", "NA if undefined, including no edges or zero endpoint-degree variance.")
    set_na_rule("louvain_modularity", "NA if no selected edges.")
    set_na_rule("mean_positive_abs_beta", "NA if no positive edges.")
    set_na_rule("mean_negative_abs_beta", "NA if no negative edges.")

    dictionary <- network_metrics[c("metric", "definition", "weighting", "na_rule")]
    dictionary$scope <- "network"
    dictionary <- dictionary[c("scope", "metric", "definition", "weighting", "na_rule")]
    append_dictionary <- function(scope, descriptions, weighting, na_rules = NULL) {
        nr <- rep("Defined for every row.", length(descriptions))
        if (!is.null(na_rules)) nr[match(names(na_rules), names(descriptions))] <- unname(na_rules)
        dictionary <<- rbind(dictionary, data.frame(
            scope = scope, metric = names(descriptions), definition = unname(descriptions),
            weighting = weighting, na_rule = nr, stringsAsFactors = FALSE
        ))
    }
    append_dictionary("node", c(
        name = "OTU identifier, preserving the retained input order.",
        n_detected = "Number of samples in this network with a positive count.",
        prevalence = "Fraction of samples in this network with a positive count.",
        mean_relative_abundance = "Mean relative abundance using sample totals of the group input table, including zeros.",
        max_relative_abundance = "Largest input-table relative abundance across samples.",
        highest_abundance_sample = "Sample with the largest input-table relative abundance; first tie wins.",
        clr_variance = "Diagnostic variance after natural-log(count+1) sample-wise centering; not model input.",
        degree = "Number of selected incident edges.",
        degree_normalized = "Degree / (all retained nodes - 1).",
        component = "Connected-component identifier.",
        isolated = "TRUE if degree equals zero.",
        positive_degree = "Number of incident positive-coefficient edges.",
        negative_degree = "Number of incident negative-coefficient edges.",
        ambiguous_degree = "Number of incident ambiguous-sign edges.",
        abs_beta_strength = "Sum of absolute symmetric MB coefficients on incident edges.",
        positive_abs_beta_strength = "Sum of absolute MB coefficients on incident positive edges.",
        negative_abs_beta_strength = "Sum of absolute MB coefficients on incident negative edges.",
        ambiguous_abs_beta_strength = "Sum of absolute MB coefficients on incident ambiguous edges.",
        betweenness_raw = "Sum of the fraction of shortest paths through this node over unordered endpoint pairs.",
        betweenness_normalized = "Raw betweenness / choose(n_nodes-1,2), using all retained nodes.",
        harmonic_centrality_raw = "Sum of inverse hop distances to other nodes; unreachable nodes contribute zero.",
        harmonic_centrality_normalized = "Raw harmonic centrality / (all retained nodes - 1).",
        local_clustering = "Edges between neighbors / choose(degree,2).",
        coreness = "Largest k-core containing this node, using the selected binary topology.",
        triangle_count = "Number of triangles containing this node; each global triangle appears at three nodes.",
        module = "Louvain module ID on nonisolated nodes, ranked by size then input order.",
        within_module_degree = "Number of incident selected edges to nodes in the same Louvain module.",
        within_module_degree_z = "Within-module degree centered on its module mean and divided by population SD.",
        participation_coefficient = "1-sum_s[(edges from this node to module s / degree)^2]."
    ), "Binary unweighted topology except explicitly named MB-coefficient strength and abundance fields.",
    c(degree_normalized = "NA if fewer than two nodes.",
      betweenness_normalized = "NA if fewer than three nodes.",
      harmonic_centrality_normalized = "NA if fewer than two nodes.",
      local_clustering = "NA for degree<2; not silently replaced by zero in the node table.",
      module = "NA for isolated nodes.", within_module_degree = "NA for isolated nodes.",
      within_module_degree_z = "NA for isolates or modules with zero population SD of within-module degree.",
      participation_coefficient = "NA for isolated nodes; no hub/keystone role threshold is assigned."))
    append_dictionary("component", c(
        component = "Connected-component ID, matching the node table.",
        n_nodes = "Number of nodes in this component, including singleton isolates.",
        n_edges = "Number of selected edges in this component.",
        node_fraction = "Component node count / all retained nodes.",
        positive_edges = "Positive-coefficient edges in this component.",
        negative_edges = "Negative-coefficient edges in this component.",
        ambiguous_edges = "Ambiguous-sign edges in this component.",
        density = "Component edges / choose(component nodes,2).",
        mean_degree = "Mean degree in this component.",
        triangle_count = "Number of unique triangles in this component.",
        connected_triplets_count = "Sum of choose(degree,2) over nodes in this component.",
        global_transitivity = "Three times triangles / connected triplets within this component.",
        mean_shortest_path = "Mean hop distance over distinct unordered pairs in this connected component.",
        diameter = "Maximum hop distance in this component; zero for a singleton.",
        is_selected_largest_component = "TRUE for the selected LCC; first component wins size ties."
    ), "Binary unweighted connected-component topology.",
    c(density = "NA for a singleton component.",
      global_transitivity = "NA if this component has no connected triplets.",
      mean_shortest_path = "NA for a singleton component."))
    append_dictionary("module", c(
        module = "Louvain module ID, matching the node table; isolates are unassigned.",
        n_nodes = "Number of nonisolated nodes assigned to this module.",
        internal_edges = "Selected edges with both endpoints in this module.",
        boundary_edges = "Selected edges with exactly one endpoint in this module; cross-module edges count at both modules.",
        internal_positive_edges = "Internal positive-coefficient edges.",
        internal_negative_edges = "Internal negative-coefficient edges.",
        internal_ambiguous_edges = "Internal ambiguous-sign edges.",
        internal_density = "Internal edges / choose(module nodes,2).",
        mean_total_degree = "Mean node degree including edges to other modules.",
        mean_within_module_degree = "Mean number of within-module neighbors.",
        modularity_contribution = "Internal_edges/m - resolution*(sum_total_degree/(2*m))^2; contributions sum to Q.",
        component_ids = "Semicolon-separated connected-component IDs represented in this module."
    ), "Unsigned unweighted Louvain partition; coefficient sign is only reported descriptively.",
    c(internal_density = "NA for a singleton module."))
    append_dictionary("degree_distribution", c(
        degree = "Degree value, including zero and unobserved values up to the observed maximum.",
        node_count = "Number of retained nodes with this degree.",
        proportion = "Node count / all retained nodes, including isolates."
    ), "Binary unweighted degree.")

    list(network_metrics = network_metrics, node_metrics = nodes,
         component_metrics = component_metrics, module_metrics = module_metrics,
         degree_distribution = degree_distribution, metric_dictionary = dictionary,
         summary = as.list(setNames(as.numeric(values), names(values))))
}

# =============================================================================
# 单次拟合的各个步骤
# =============================================================================

# 过滤：在“当前这批样本”内计算 prevalence 和平均相对丰度。
# common-n 分析会传入抽到的样本，因此过滤条件的含义在不同样本量下保持一致。
apply_filters <- function(counts, prevalence_level, cfg) {
    n <- ncol(counts)
    depth <- colSums(counts)
    relative <- sweep(counts, 2, depth, "/")
    detected <- rowSums(counts > 0)
    prevalence <- detected / n
    mean_ra <- rowMeans(relative)
    var_counts <- apply(counts, 1, var)
    var_relative <- apply(relative, 1, var)
    required <- max(cfg$min_detected, ceiling(prevalence_level * n - 1e-12))
    keep <- detected >= required & mean_ra >= cfg$mean_relative &
        var_counts > 0 & var_relative > 0
    reasons <- vapply(seq_len(nrow(counts)), function(i) {
        why <- character()
        if (prevalence[i] + 1e-12 < prevalence_level) why <- c(why, "low_prevalence")
        if (detected[i] < cfg$min_detected) why <- c(why, "few_detected_samples")
        if (mean_ra[i] < cfg$mean_relative) why <- c(why, "low_mean_relative_abundance")
        if (var_counts[i] <= 0) why <- c(why, "constant_counts")
        if (var_relative[i] <= 0) why <- c(why, "constant_relative_abundance")
        paste(why, collapse = ";")
    }, character(1))
    audit <- data.frame(
        OTU_ID = rownames(counts), n_detected = detected, prevalence = prevalence,
        mean_relative_abundance = mean_ra,
        max_relative_abundance = apply(relative, 1, max),
        highest_abundance_sample = colnames(counts)[max.col(relative, ties.method = "first")],
        variable_counts = var_counts > 0, variable_relative = var_relative > 0,
        retained = keep, exclusion_reason = reasons, row.names = NULL
    )
    filtered <- counts[keep, , drop = FALSE]
    sample_audit <- data.frame(
        Sample_ID = colnames(counts), input_counts = depth,
        retained_counts = colSums(filtered),
        retained_fraction = colSums(filtered) / depth,
        input_detected_otus = colSums(counts > 0),
        retained_detected_otus = colSums(filtered > 0),
        retained_sample = TRUE, exclusion_reason = "", row.names = NULL
    )
    qc <- list(
        input_otus = nrow(counts), input_samples = n, input_count_total = sum(counts),
        input_zero_fraction = mean(counts == 0), retained_otus = sum(keep),
        retained_samples = n, retained_count_total = sum(filtered),
        retained_zero_fraction = if (length(filtered)) mean(filtered == 0) else NULL,
        min_sample_retained_fraction = min(sample_audit$retained_fraction),
        prevalence_level = prevalence_level, required_detected_samples = required,
        relative_abundance_denominator = "Each sample total in the group input table (04-D*_otusDF.txt)",
        filtering_changed_sample_set = FALSE
    )
    list(audit = audit, filtered = filtered, sample_audit = sample_audit, qc = qc,
         required = required)
}

# 仅作诊断：检查内部 CLR 后是否有零方差 OTU；真正建模时传入的仍是原始计数。
clr_diagnostic <- function(X) {
    log_for_check <- log(X + 1)
    clr_for_check <- log_for_check - rowMeans(log_for_check)
    clr_var <- apply(clr_for_check, 2, var)
    if (any(!is.finite(clr_var) | clr_var <= 0))
        stop("Some OTUs would have zero/non-finite variance after internal CLR: ",
             paste(colnames(X)[!is.finite(clr_var) | clr_var <= 0], collapse = ", "),
             ". Resolve explicitly; no extra OTUs were silently dropped.", call. = FALSE)
    clr_var
}

# 每个 组 x prevalence x 样本集 只拟合一次。
# 不稳定性路径与 thresh 无关（thresh 只决定在路径上选哪个 lambda），
# 所以 3 个 thresh 共用同一套子抽样，比较时是配对的，也不必重复计算。
fit_spiec_easi <- function(X, cfg, ncores) {
    model_warnings <- character()
    fit <- withCallingHandlers(
        SpiecEasi::spiec.easi(
            X, method = "mb", sym = "or", verbose = FALSE,
            sel.criterion = "stars", pulsar.select = TRUE,
            nlambda = cfg$nlambda, lambda.min.ratio = cfg$lambda_min_ratio,
            pulsar.params = list(
                thresh = max(cfg$thresh_grid), subsample.ratio = cfg$subsample_ratio,
                rep.num = cfg$rep_num, seed = cfg$seed, ncores = ncores
            )
        ),
        warning = function(w) {
            model_warnings <<- unique(c(model_warnings, conditionMessage(w)))
            invokeRestart("muffleWarning")
        }
    )
    list(fit = fit, warnings = model_warnings)
}

# 与 pulsar:::.starsind 规则相同：第一次达到 thresh 的前一个 lambda；
# 整条路径都没有达到 thresh 时，落在路径末端（最小 lambda），后面会被标记。
select_stars_index <- function(instability, thresh) {
    if (any(instability >= thresh))
        max(which.max(instability >= thresh) - 1L, 1L) else length(instability)
}

# 把 StARS 的选择结果切换到路径上的另一个位置，之后继续使用官方提取函数。
set_selected_index <- function(fit, index) {
    fit$select$stars$opt.index <- index
    fit$refit$stars <- fit$est$path[[index]]
    fit
}

# 审计 pulsar 原生不稳定性得分与“唯一无向 OTU 对”统计量的尺度关系。
# 只记录，不改变官方阈值和选择。pulsar 对全对称矩阵算出的得分是 Liu 等定义的 2 倍，
# 因此原生 thresh = 0.05 相当于唯一边统计量 0.025。
audit_stars <- function(fit, X, out) {
    lambda <- as.numeric(fit$lambda)
    instability <- as.numeric(fit$select$stars$summary)
    if (length(lambda) < 2 || length(instability) != length(lambda) || any(!is.finite(instability)))
        stop("Invalid StARS path.", call. = FALSE)
    merges <- fit$select$stars$merge
    independent_raw <- rep(NA_real_, length(lambda))
    for (i in seq_len(min(length(merges), length(lambda)))) {
        freq <- as.matrix(merges[[i]])
        if (!identical(dim(freq), c(ncol(X), ncol(X))) ||
            any(!is.finite(freq)) || any(freq < 0 | freq > 1)) next
        freq <- pmax(freq, t(freq))
        # 包含全部 p*(p-1)/2 个 OTU 对，包括频率为 0 的 OTU 对。
        unique_frequency <- freq[upper.tri(freq)]
        independent_raw[i] <- mean(2 * unique_frequency * (1 - unique_frequency))
    }
    independent_instability <- cummax(independent_raw)
    valid_audit <- length(merges) == length(lambda) && all(is.finite(independent_instability))
    scale_factor <- NA_real_
    scale_status <- "unrecognized"
    if (valid_audit) {
        if (all(instability == 0 & independent_instability == 0)) {
            scale_status <- "undetermined_all_zero"
        } else if (all(abs(instability - independent_instability) <= 1e-8)) {
            scale_factor <- 1
            scale_status <- "identified"
        } else if (all(abs(instability - 2 * independent_instability) <= 1e-8)) {
            scale_factor <- 2
            scale_status <- "identified"
        }
    }
    ratio <- rep(NA_real_, length(lambda))
    nonzero <- is.finite(independent_instability) & independent_instability > 0
    ratio[nonzero] <- instability[nonzero] / independent_instability[nonzero]
    compatibility <- data.frame(
        index = seq_along(lambda), lambda = lambda,
        official_instability = instability,
        independent_raw_instability = independent_raw,
        independent_instability = independent_instability,
        official_to_independent_ratio = ratio,
        native_score_scale_factor = scale_factor,
        native_score_scale_status = scale_status,
        difference_after_scale = instability - scale_factor * independent_instability
    )
    write_tsv(compatibility, out("stars_compatibility_check.tsv"))
    path <- data.frame(index = seq_along(lambda), lambda = lambda, instability = instability,
                       unique_edge_instability = independent_instability,
                       native_score_scale_factor = scale_factor,
                       native_score_scale_status = scale_status)
    write_tsv(path, out("stars_path.tsv"))
    if (scale_status == "unrecognized")
        stop("Unrecognized StARS score discrepancy; inspect stars_compatibility_check.tsv ",
             "and dependency versions. No final network is exported.", call. = FALSE)
    list(lambda = lambda, instability = instability,
         unique_edge_instability = independent_instability,
         scale_factor = scale_factor, scale_status = scale_status)
}

# 在选定的 lambda 位置提取网络并计算全部拓扑指标。
# 最终拓扑只来自 getRefit；系数只作描述，方向相反的边标记为 ambiguous。
build_network <- function(fit, index, X, audit, clr_var, seed) {
    fit <- set_selected_index(fit, index)
    taxa <- colnames(X)
    p <- length(taxa)
    A <- as.matrix(SpiecEasi::getRefit(fit))
    raw_beta <- as.matrix(SpiecEasi::getOptBeta(fit))
    B <- as.matrix(SpiecEasi::symBeta(SpiecEasi::getOptBeta(fit), mode = "maxabs"))
    S <- as.matrix(SpiecEasi::getOptMerge(fit))  # 已经除以 rep.num
    for (mat in list(A, raw_beta, B, S)) {
        if (!identical(dim(mat), c(p, p)) || any(!is.finite(mat)))
            stop("Unexpected dimensions/non-finite network values.", call. = FALSE)
    }
    if (max(abs(B - t(B))) > 1e-10)
        stop("symBeta returned a non-symmetric matrix; inspect installed version.", call. = FALSE)
    if (min(S) < -1e-10 || max(S) > 1 + 1e-10)
        stop("Selection frequencies are outside [0,1]; do not divide blindly.", call. = FALSE)
    A <- (A != 0) | (t(A) != 0)
    diag(A) <- FALSE
    S <- pmax(S, t(S))          # 兼容全对称和单三角两种存储方式
    diag(S) <- 0
    B[!A] <- 0
    diag(B) <- 0
    dimnames(A) <- dimnames(raw_beta) <- dimnames(B) <- dimnames(S) <- list(taxa, taxa)

    ij <- which(upper.tri(A) & A, arr.ind = TRUE)
    beta_ij <- raw_beta[ij]
    beta_ji <- raw_beta[ij[, 2:1, drop = FALSE]]
    conflict <- beta_ij != 0 & beta_ji != 0 & sign(beta_ij) != sign(beta_ji)
    edge_sign <- as.character(ifelse(conflict | B[ij] == 0, "ambiguous",
                                     ifelse(B[ij] > 0, "positive", "negative")))
    edges <- data.frame(
        source = taxa[ij[, 1]], target = taxa[ij[, 2]], beta = B[ij],
        weight = abs(B[ij]), beta_ij = beta_ij, beta_ji = beta_ji,
        sign_conflict = conflict, sign = edge_sign, selection_frequency = S[ij],
        stringsAsFactors = FALSE
    )
    nodes <- audit[match(taxa, audit$OTU_ID),
                   c("OTU_ID", "n_detected", "prevalence", "mean_relative_abundance",
                     "max_relative_abundance", "highest_abundance_sample")]
    names(nodes)[1] <- "name"
    nodes$clr_variance <- as.numeric(clr_var[taxa])
    g <- igraph::graph_from_data_frame(
        edges[c("source", "target")], directed = FALSE, vertices = nodes)
    metrics <- compute_network_metrics(g, nodes, edges, seed = seed, resolution = 1)
    list(A = A, B = B, S = S, edges = edges, metrics = metrics,
         components = igraph::components(g)$no)
}

# 写出单个网络的结果；p x p 矩阵只在全样本网络中保存。
write_network_files <- function(net, dir, with_matrices) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    out <- function(name) file.path(dir, name)
    write.csv(net$edges, out("edges.csv"), row.names = FALSE, na = "NA")
    write.csv(net$metrics$node_metrics, out("node_metrics.csv"), row.names = FALSE, na = "NA")
    for (file in c("network_metrics", "component_metrics", "module_metrics", "degree_distribution")) {
        write.csv(net$metrics[[file]], out(paste0(file, ".csv")), row.names = FALSE, na = "NA")
    }
    if (with_matrices) {
        write_matrix_gz(net$A * 1L, out("adjacency.tsv.gz"))
        write_matrix_gz(net$B, out("B_sym.tsv.gz"))
        write_matrix_gz(net$S, out("selection_frequency.tsv.gz"))
    }
}

# 一个任务 = 一个 组 x prevalence x 样本集：过滤 -> 拟合 -> 审计 -> 各 thresh 下提取网络。
# 全部成功后才写 task_result.rds，它同时是续跑时判断“任务已完成”的标记。
run_fit_task <- function(task, counts_by_group, cfg, inner_cores) {
    dir.create(task$dir, recursive = TRUE, showWarnings = FALSE)
    out <- function(name) file.path(task$dir, name)
    is_full <- task$analysis == "full_sample"
    samples <- strsplit(task$samples, ";", fixed = TRUE)[[1]]
    counts <- counts_by_group[[task$group]][, samples, drop = FALSE]
    flt <- apply_filters(counts, task$prevalence, cfg)
    write_tsv(flt$audit, out("otu_filter_audit.tsv"))
    write_tsv(flt$sample_audit, out("sample_filter_audit.tsv"))
    write_json(flt$qc, out("input_qc.json"))
    if (nrow(flt$filtered) < 4)
        stop("Fewer than four OTUs pass the filters; no thresholds were changed.", call. = FALSE)
    if (any(colSums(flt$filtered) == 0))
        stop("Filtering leaves a zero-total sample: ",
             paste(colnames(flt$filtered)[colSums(flt$filtered) == 0], collapse = ", "),
             call. = FALSE)

    X <- t(flt$filtered)
    storage.mode(X) <- "double"
    clr_var <- clr_diagnostic(X)
    if (is_full) write_matrix(flt$filtered, out("filtered_OTU_counts.tsv"))

    fitted <- fit_spiec_easi(X, cfg, inner_cores)
    fit <- fitted$fit
    if (is_full && cfg$save_full_model) saveRDS(fit, out("model.rds"))
    aud <- audit_stars(fit, X, out)
    writeLines(fitted$warnings, out("model_warnings.txt"))
    # 安全校验：自己的选择规则必须与 pulsar 在拟合阈值下的结果一致
    if (select_stars_index(aud$instability, max(cfg$thresh_grid)) !=
        as.integer(SpiecEasi::getOptInd(fit)))
        stop("Local StARS selection disagrees with pulsar's selection.", call. = FALSE)

    built <- list()      # 不同 thresh 选到同一 lambda 时复用同一网络
    rows <- list()
    networks <- list()
    dictionary <- NULL
    for (thresh in cfg$thresh_grid) {
        index <- select_stars_index(aud$instability, thresh)
        key <- as.character(index)
        if (is.null(built[[key]]))
            built[[key]] <- build_network(fit, index, X, flt$audit, clr_var, cfg$seed)
        net <- built[[key]]
        crossed <- any(aud$instability >= thresh)
        at_boundary <- index %in% c(1L, length(aud$lambda))
        label <- sprintf("thresh_%.3f", thresh)
        write_network_files(net, file.path(task$dir, label), with_matrices = is_full)
        rows[[label]] <- cbind(
            data.frame(
                analysis = task$analysis, group = task$group, n_samples = ncol(counts),
                prevalence = task$prevalence, rep = task$rep, thresh = thresh,
                n_input_otus = nrow(counts), required_detected = flt$required,
                retained_otus = ncol(X), min_sample_retained_fraction =
                    flt$qc$min_sample_retained_fraction,
                selected_index = index, selected_lambda = aud$lambda[index],
                selected_instability = aud$instability[index],
                selected_unique_edge_instability = aud$unique_edge_instability[index],
                max_path_instability = max(aud$instability),
                native_score_scale_factor = aud$scale_factor,
                equivalent_unique_edge_threshold = thresh / aud$scale_factor,
                threshold_crossed = crossed, selected_at_path_boundary = at_boundary,
                directional_sign_conflicts = sum(net$edges$sign_conflict),
                stringsAsFactors = FALSE
            ),
            as.data.frame(net$metrics$summary)
        )
        networks[[label]] <- list(
            taxa = colnames(X), edges = net$edges[c("source", "target", "sign")],
            degree = setNames(net$metrics$node_metrics$degree, net$metrics$node_metrics$name),
            index = index
        )
        dictionary <- net$metrics$metric_dictionary
    }
    result <- list(task = task, rows = do.call(rbind, rows), networks = networks,
                   dictionary = dictionary, warnings = fitted$warnings)
    # 先写临时文件再改名，避免中断时留下损坏的完成标记
    saveRDS(result, out("task_result.tmp"))
    file.rename(out("task_result.tmp"), out("task_result.rds"))
    invisible(TRUE)
}

# 单个任务失败不终止整批：记录错误后继续，最后汇总到 failed_tasks.tsv。
run_task_safely <- function(task, counts_by_group, cfg, inner_cores, progress_file) {
    result_file <- file.path(task$dir, "task_result.rds")
    if (file.exists(result_file)) return(list(task_id = task$task_id, status = "skipped", error = ""))
    t0 <- Sys.time()
    outcome <- tryCatch({
        run_fit_task(task, counts_by_group, cfg, inner_cores)
        list(status = "done", error = "")
    }, error = function(e) list(status = "failed", error = conditionMessage(e)))
    if (outcome$status == "failed")
        writeLines(outcome$error, file.path(task$dir, "task_error.txt"))
    cat(sprintf("%s\t%s\t%s\t%.1f\t%s\n", utc_now(), task$task_id, outcome$status,
                as.numeric(difftime(Sys.time(), t0, units = "secs")), outcome$error),
        file = progress_file, append = TRUE)
    list(task_id = task$task_id, status = outcome$status, error = outcome$error)
}

# =============================================================================
# 实验设计：列出全部任务，并预先固定 common-n 的抽样方案
# =============================================================================

# common-n 抽样：无放回、同一 组 x n 内不重复。必须在拟合之前全部生成，
# 因为 pulsar 拟合时会执行 set.seed(NULL) 重置全局随机数。
# 每个 组 x n 用独立种子，所以增减其他分组不影响这里的抽样结果。
draw_common_n <- function(samples, group, n, reps, seed) {
    possible <- choose(length(samples), n)
    target <- min(reps, possible)
    set.seed(seed + 1000L * sum(utf8ToInt(group)) + n)
    draws <- list()
    seen <- character()
    while (length(draws) < target) {
        pick <- sort(sample(seq_along(samples), n))
        key <- paste(pick, collapse = ",")
        if (!key %in% seen) {
            seen <- c(seen, key)
            draws[[length(draws) + 1L]] <- samples[pick]
        }
    }
    draws
}

build_design <- function(cfg, counts_by_group, root) {
    tasks <- list()
    add_task <- function(analysis, group, prevalence, n, rep, samples, dir) {
        tasks[[length(tasks) + 1L]] <<- data.frame(
            task_id = gsub("/", ":", substring(dir, nchar(root) + 2L), fixed = TRUE),
            analysis = analysis, group = group, prevalence = prevalence, n_target = n,
            rep = rep, n_group_samples = ncol(counts_by_group[[group]]),
            samples = paste(samples, collapse = ";"), dir = dir, stringsAsFactors = FALSE
        )
    }
    if (cfg$analysis %in% c("all", "full_sample")) {
        for (group in cfg$groups) for (prevalence in cfg$prevalence_grid) {
            samples <- colnames(counts_by_group[[group]])
            add_task("full_sample", group, prevalence, length(samples), 0L, samples,
                     file.path(root, "full_sample", group,
                               sprintf("prev%02d", round(prevalence * 100))))
        }
    }
    if (cfg$analysis %in% c("all", "common_n")) {
        for (group in cfg$groups) for (n in cfg$common_n) {
            samples <- colnames(counts_by_group[[group]])
            if (n > length(samples)) {
                message(sprintf("Skip common-n: %s has only %d samples (n=%d).",
                                group, length(samples), n))
                next
            }
            draws <- draw_common_n(samples, group, n, cfg$common_n_reps, cfg$seed)
            for (r in seq_along(draws)) {
                add_task("common_n", group, cfg$common_n_prevalence, n, r, draws[[r]],
                         file.path(root, "common_n", group, sprintf("n%02d", n),
                                   sprintf("rep%03d", r)))
            }
        }
    }
    do.call(rbind, tasks)
}

# =============================================================================
# 汇总：敏感性比较表和稳定性指标
# =============================================================================

edge_keys <- function(edges) {
    if (!nrow(edges)) return(character())
    paste(pmin(edges$source, edges$target), pmax(edges$source, edges$target), sep = "|")
}
keys_within <- function(edges, taxa) {
    edge_keys(edges[edges$source %in% taxa & edges$target %in% taxa, , drop = FALSE])
}

# 比较两个网络。OTU 集合可能不同，所以边重合度只在共有 OTU 的子图内计算，
# 否则“OTU 被过滤掉”会被误算成“边不稳定”。
compare_networks <- function(a, b) {
    shared <- intersect(a$taxa, b$taxa)
    ea <- keys_within(a$edges, shared)
    eb <- keys_within(b$edges, shared)
    common <- length(intersect(ea, eb))
    union_size <- length(union(ea, eb))
    rho <- if (length(shared) >= 3)
        suppressWarnings(cor(a$degree[shared], b$degree[shared], method = "spearman")) else NA_real_
    data.frame(
        otus_a = length(a$taxa), otus_b = length(b$taxa), shared_otus = length(shared),
        edges_a = nrow(a$edges), edges_b = nrow(b$edges),
        edges_a_in_shared = length(ea), edges_b_in_shared = length(eb),
        common_edges = common,
        jaccard_shared_otus = if (union_size) common / union_size else NA_real_,
        degree_spearman_shared_otus = rho,
        same_selected_index = a$index == b$index
    )
}

read_task_results <- function(tasks) {
    results <- vector("list", nrow(tasks))
    names(results) <- tasks$task_id
    for (i in seq_len(nrow(tasks))) {
        path <- file.path(tasks$dir[i], "task_result.rds")
        if (file.exists(path)) results[[i]] <- readRDS(path)
    }
    results
}

# 对每个指标做分布汇总（common-n 各次抽样之间）
summarise_metrics <- function(rows, by) {
    skip <- c(by, "rep", "louvain_resolution", "louvain_seed", "largest_component_id")
    metric_cols <- setdiff(names(rows)[vapply(rows, function(x) is.numeric(x) || is.logical(x),
                                              logical(1))], skip)
    cells <- split(rows, rows[by], drop = TRUE, sep = "\r")
    do.call(rbind, lapply(cells, function(cell) {
        do.call(rbind, lapply(metric_cols, function(metric) {
            x <- as.numeric(cell[[metric]])
            ok <- x[is.finite(x)]
            cbind(cell[1, by, drop = FALSE], data.frame(
                metric = metric, n_networks = nrow(cell), n_defined = length(ok),
                mean = if (length(ok)) mean(ok) else NA_real_,
                sd = if (length(ok) > 1) sd(ok) else NA_real_,
                cv = if (length(ok) > 1 && mean(ok) != 0) sd(ok) / abs(mean(ok)) else NA_real_,
                median = if (length(ok)) median(ok) else NA_real_,
                q025 = if (length(ok)) unname(quantile(ok, 0.025)) else NA_real_,
                q975 = if (length(ok)) unname(quantile(ok, 0.975)) else NA_real_
            ))
        }))
    }))
}

aggregate_results <- function(tasks, cfg, root) {
    dir <- file.path(root, "summary")
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    out <- function(name) file.path(dir, name)
    results <- read_task_results(tasks)
    done <- !vapply(results, is.null, logical(1))
    labels <- sprintf("thresh_%.3f", cfg$thresh_grid)
    all_rows <- do.call(rbind, lapply(results[done], `[[`, "rows"))
    if (is.null(all_rows)) return(invisible(FALSE))
    rownames(all_rows) <- NULL
    dictionary <- results[done][[1]]$dictionary
    write.csv(dictionary, out("metric_dictionary.csv"), row.names = FALSE, na = "NA")

    full <- tasks$analysis == "full_sample" & done
    common <- tasks$analysis == "common_n" & done
    pair_grid <- function(x) if (length(x) > 1) as.data.frame(t(combn(x, 2))) else NULL

    # --- 1) 全样本：thresh x prevalence 全因子的网络指标 ---
    if (any(full)) {
        full_rows <- all_rows[all_rows$analysis == "full_sample", ]
        write_tsv(full_rows, out("01_full_sample_network_metrics.tsv"))

        # 2) 选模阈值敏感性：同一 组 x prevalence 下，thresh 两两比较
        thresh_pairs <- pair_grid(cfg$thresh_grid)
        write_tsv(do.call(rbind, lapply(results[full], function(res) {
            do.call(rbind, lapply(seq_len(nrow(thresh_pairs)), function(k) {
                a <- thresh_pairs[k, 1]; b <- thresh_pairs[k, 2]
                cbind(data.frame(group = res$task$group, prevalence = res$task$prevalence,
                                 thresh_a = a, thresh_b = b),
                      compare_networks(res$networks[[sprintf("thresh_%.3f", a)]],
                                       res$networks[[sprintf("thresh_%.3f", b)]]))
            }))
        })), out("02_threshold_sensitivity_pairwise.tsv"))

        # 3) 筛选条件敏感性：同一 组 x thresh 下，prevalence 两两比较（在共有 OTU 内）
        full_results <- results[full]
        rows <- list()
        for (group in unique(tasks$group[full])) {
            set <- Filter(function(r) r$task$group == group, full_results)
            prev <- vapply(set, function(r) r$task$prevalence, numeric(1))
            if (length(prev) < 2) next
            pairs <- t(combn(seq_along(prev), 2))
            for (label in labels) for (k in seq_len(nrow(pairs))) {
                i <- pairs[k, 1]; j <- pairs[k, 2]
                rows[[length(rows) + 1L]] <- cbind(
                    data.frame(group = group, thresh = as.numeric(sub("thresh_", "", label)),
                               prevalence_a = prev[i], prevalence_b = prev[j]),
                    compare_networks(set[[i]]$networks[[label]], set[[j]]$networks[[label]]))
            }
        }
        if (length(rows)) write_tsv(do.call(rbind, rows), out("03_prevalence_sensitivity_pairwise.tsv"))
    }

    # --- 4)-7) common-n 重采样稳定性 ---
    if (any(common)) {
        common_rows <- all_rows[all_rows$analysis == "common_n", ]
        write_tsv(common_rows, out("04_common_n_replicate_metrics.tsv"))
        write_tsv(summarise_metrics(common_rows, c("group", "n_samples", "thresh")),
                  out("05_common_n_metric_summary.tsv"))

        stability <- list()
        frequency <- list()
        cell_ids <- unique(tasks[common, c("group", "n_target", "n_group_samples", "prevalence")])
        for (cell in seq_len(nrow(cell_ids))) {
            info <- cell_ids[cell, ]
            ids <- which(common & tasks$group == info$group & tasks$n_target == info$n_target)
            set <- results[ids]
            sample_sets <- strsplit(tasks$samples[ids], ";", fixed = TRUE)
            reference <- results[which(full & tasks$group == info$group &
                                           tasks$prevalence == info$prevalence)]
            for (label in labels) {
                nets <- lapply(set, function(r) r$networks[[label]])
                # 抽样之间两两比较：边重合度与度序列相关
                pair_stats <- NULL
                overlap <- NA_real_
                if (length(nets) > 1) {
                    pairs <- t(combn(length(nets), 2))
                    pair_stats <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(k)
                        compare_networks(nets[[pairs[k, 1]]], nets[[pairs[k, 2]]])))
                    # 样本重合度：抽样分数越高，抽样之间越相似，解释稳定性时要一并看
                    overlap <- mean(vapply(seq_len(nrow(pairs)), function(k)
                        length(intersect(sample_sets[[pairs[k, 1]]], sample_sets[[pairs[k, 2]]])) /
                            info$n_target, numeric(1)))
                }
                # 与同组全样本参考网络比较（同 prevalence、同 thresh）
                ref_stats <- NULL
                if (length(reference) == 1) {
                    ref_stats <- do.call(rbind, lapply(nets, compare_networks,
                                                       b = reference[[1]]$networks[[label]]))
                }
                avg <- function(x) if (length(x) && any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
                spread <- function(x) if (sum(is.finite(x)) > 1) sd(x[is.finite(x)]) else NA_real_
                thresh <- as.numeric(sub("thresh_", "", label))
                cell_rows <- all_rows[all_rows$analysis == "common_n" & all_rows$group == info$group &
                                          all_rows$n_samples == info$n_target &
                                          all_rows$thresh == thresh, ]
                stability[[length(stability) + 1L]] <- data.frame(
                    group = info$group, n_samples = info$n_target,
                    n_group_samples = info$n_group_samples,
                    sampling_fraction = info$n_target / info$n_group_samples,
                    thresh = thresh, n_draws = length(nets),
                    fraction_threshold_crossed = mean(cell_rows$threshold_crossed),
                    fraction_path_boundary = mean(cell_rows$selected_at_path_boundary),
                    fraction_empty_network = mean(cell_rows$n_edges == 0),
                    mean_pairwise_sample_overlap = overlap,
                    pairwise_jaccard_mean = if (is.null(pair_stats)) NA_real_ else avg(pair_stats$jaccard_shared_otus),
                    pairwise_jaccard_sd = if (is.null(pair_stats)) NA_real_ else spread(pair_stats$jaccard_shared_otus),
                    pairwise_degree_spearman_mean = if (is.null(pair_stats)) NA_real_ else avg(pair_stats$degree_spearman_shared_otus),
                    reference_jaccard_mean = if (is.null(ref_stats)) NA_real_ else avg(ref_stats$jaccard_shared_otus),
                    reference_jaccard_sd = if (is.null(ref_stats)) NA_real_ else spread(ref_stats$jaccard_shared_otus),
                    reference_edge_recall_mean = if (is.null(ref_stats)) NA_real_ else
                        avg(ref_stats$common_edges / ref_stats$edges_b_in_shared),
                    reference_edge_precision_mean = if (is.null(ref_stats)) NA_real_ else
                        avg(ref_stats$common_edges / ref_stats$edges_a_in_shared),
                    reference_degree_spearman_mean = if (is.null(ref_stats)) NA_real_ else
                        avg(ref_stats$degree_spearman_shared_otus)
                )
                # 每条边在各次抽样中出现的频率
                edge_table <- do.call(rbind, lapply(nets, function(net) data.frame(
                    key = edge_keys(net$edges), sign = net$edges$sign, stringsAsFactors = FALSE)))
                if (!is.null(edge_table) && nrow(edge_table)) {
                    tally <- table(edge_table$key)
                    ends <- do.call(rbind, strsplit(names(tally), "|", fixed = TRUE))
                    keys <- names(tally)
                    frequency[[length(frequency) + 1L]] <- data.frame(
                        group = info$group, n_samples = info$n_target, thresh = thresh,
                        otu_a = ends[, 1], otu_b = ends[, 2],
                        n_draws_present = as.integer(tally),
                        draw_frequency = as.numeric(tally) / length(nets),
                        n_positive = as.integer(table(factor(edge_table$key[edge_table$sign == "positive"], levels = keys))),
                        n_negative = as.integer(table(factor(edge_table$key[edge_table$sign == "negative"], levels = keys))),
                        in_full_sample_reference = if (length(reference) == 1)
                            keys %in% edge_keys(reference[[1]]$networks[[label]]$edges) else NA,
                        stringsAsFactors = FALSE
                    )
                }
            }
        }
        write_tsv(do.call(rbind, stability), out("06_common_n_stability.tsv"))
        if (length(frequency)) {
            freq <- do.call(rbind, frequency)
            write_tsv(freq[order(freq$group, freq$n_samples, freq$thresh, -freq$draw_frequency), ],
                      out("07_common_n_edge_frequency.tsv"))
        }
    }

    # --- 8) 选模诊断：这些网络不是 StARS 正常选出的结果，解释时必须区别对待 ---
    by <- c("analysis", "group", "n_samples", "prevalence", "thresh")
    groups <- split(all_rows, all_rows[by], drop = TRUE, sep = "\r")
    diag_table <- do.call(rbind, lapply(groups, function(x) cbind(
        x[1, by, drop = FALSE],
        data.frame(n_networks = nrow(x),
                   retained_otus_median = median(x$retained_otus),
                   n_threshold_not_crossed = sum(!x$threshold_crossed),
                   n_at_path_boundary = sum(x$selected_at_path_boundary),
                   n_empty_network = sum(x$n_edges == 0),
                   median_max_path_instability = median(x$max_path_instability)))))
    rownames(diag_table) <- NULL
    write_tsv(diag_table[order(diag_table$analysis, diag_table$group, diag_table$n_samples,
                               diag_table$prevalence, diag_table$thresh), ],
              out("08_selection_diagnostics.tsv"))

    writeLines(c(
        "StARS threshold is not a p-value or an FDR level.",
        "Thresholds apply to the native pulsar score; see native_score_scale_factor and equivalent_unique_edge_threshold.",
        "threshold_crossed=FALSE: the path never reached thresh, so the minimum-lambda endpoint was used and the network is provisional.",
        "Selection frequency is not the probability that an edge is true.",
        "MB beta is a penalized coefficient, not a correlation or interaction strength.",
        "Opposite directional coefficient signs are labelled ambiguous.",
        "All retained OTUs, including isolates, are included in the node and network metrics.",
        "Topology statistics use a binary undirected graph and unweighted hop distances.",
        "Louvain modules ignore coefficient sign; isolated nodes have module=NA.",
        "Pairwise edge overlap is computed within the OTUs shared by the two networks.",
        "Common-n draws from small groups overlap more; read stability together with sampling_fraction and mean_pairwise_sample_overlap.",
        "A missing selected edge does not demonstrate ecological independence."
    ), out("interpretation_notes.txt"))
    invisible(TRUE)
}

# =============================================================================
# 主流程
# =============================================================================
main <- function(cfg) {
    validate_config(cfg)
    needed <- c("SpiecEasi", "igraph", "jsonlite")
    missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing)) {
        stop("Missing packages: ", paste(missing, collapse = ", "),
             ". This script does not install packages.", call. = FALSE)
    }
    # 部分版本按字符串名解析内部估计函数，需要 attach SpiecEasi 才能找到 sparseiCov
    suppressPackageStartupMessages(library(SpiecEasi))

    # 输出目录保护：非空目录必须显式 --resume，避免不同参数的结果混在一起
    if (dir.exists(cfg$out) && !cfg$resume &&
        length(list.files(cfg$out, all.files = TRUE, no.. = TRUE)) > 0) {
        stop("Output directory is not empty: ", cfg$out,
             ". Choose a new --out directory or pass --resume.", call. = FALSE)
    }
    dir.create(cfg$out, recursive = TRUE, showWarnings = FALSE)
    cfg$input_dir <- normalizePath(cfg$input_dir, winslash = "/", mustWork = TRUE)
    cfg$out <- normalizePath(cfg$out, winslash = "/", mustWork = TRUE)
    root <- cfg$out
    out <- function(name) file.path(root, name)

    # 续跑时参数必须一致（ncores 除外，它不影响结果）
    effective <- cfg[setdiff(names(cfg), c("resume", "ncores"))]
    if (cfg$resume && file.exists(out("config_effective.rds"))) {
        if (!isTRUE(all.equal(readRDS(out("config_effective.rds")), effective)))
            stop("--resume settings differ from the previous run in this directory.", call. = FALSE)
    }
    saveRDS(effective, out("config_effective.rds"))

    start_time <- utc_now()
    final_status <- "failed_or_interrupted"
    write_json(list(status = "running", started_utc = start_time), out("run_status.json"))
    on.exit({
        writeLines(capture.output(sessionInfo()), out("sessionInfo.txt"))
        write_json(list(status = final_status, started_utc = start_time, finished_utc = utc_now()),
                   out("run_status.json"))
    }, add = TRUE)

    counts_by_group <- setNames(lapply(cfg$groups, function(group)
        read_counts(group_input_path(cfg, group))), cfg$groups)
    tasks <- build_design(cfg, counts_by_group, root)
    write_tsv(tasks[setdiff(names(tasks), "dir")], out("task_manifest.tsv"))

    # 记录运行环境和输入文件校验值，便于复现
    run_info <- cfg
    run_info$method <- "mb"
    run_info$sym <- "or"
    run_info$sel_criterion <- "stars"
    run_info$fit_thresh <- max(cfg$thresh_grid)
    run_info$input_md5 <- as.list(setNames(vapply(cfg$groups, function(group)
        unname(tools::md5sum(group_input_path(cfg, group))), character(1)), cfg$groups))
    run_info$versions <- lapply(setNames(nm = c("SpiecEasi", "pulsar", "huge", "igraph")),
                                function(pkg) as.character(utils::packageVersion(pkg)))
    run_info$pseudocount_and_transform <- "spiec.easi internal: counts + 1, then sample-wise CLR"
    run_info$metrics_topology <- "binary, undirected; all retained OTUs including isolates"
    run_info$metrics_distance <- "unweighted hop count"
    run_info$community_algorithm <- "Louvain on nonisolated nodes; unsigned, unweighted"
    run_info$community_resolution <- 1
    run_info$community_seed <- cfg$seed
    write_json(run_info, out("config.json"))

    progress_file <- out("progress.tsv")
    if (!file.exists(progress_file))
        cat("finished_utc\ttask_id\tstatus\tseconds\terror\n", file = progress_file)
    task_list <- split(tasks, seq_len(nrow(tasks)))
    full_tasks <- Filter(function(x) x$analysis == "full_sample", task_list)
    common_tasks <- Filter(function(x) x$analysis == "common_n", task_list)
    message(sprintf("Design: %d full-sample fits, %d common-n fits, %d thresholds each.",
                    length(full_tasks), length(common_tasks), length(cfg$thresh_grid)))

    # 全样本拟合：逐个运行，ncores 用在 StARS 子抽样上（OTU 多的任务收益大）
    outcomes <- lapply(full_tasks, function(task) {
        message(sprintf("[%s] %s", utc_now(), task$task_id))
        run_task_safely(task, counts_by_group, cfg, cfg$ncores, progress_file)
    })

    # common-n 拟合：数量多、单次快。Windows 上每次拟合新建 PSOCK 集群要多花约 10 秒，
    # 因此改为任务级并行（同时 ncores 个任务，每个任务内 StARS 单核），总占用仍是 ncores。
    if (length(common_tasks)) {
        message(sprintf("[%s] Starting %d common-n fits on %d workers.",
                        utc_now(), length(common_tasks), cfg$ncores))
        cl <- parallel::makePSOCKcluster(cfg$ncores)
        on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
        parallel::clusterEvalQ(cl, suppressPackageStartupMessages(library(SpiecEasi)))
        functions <- Filter(function(x) is.function(get(x, envir = globalenv())), ls(globalenv()))
        parallel::clusterExport(cl, functions, envir = globalenv())
        common_out <- parallel::parLapplyLB(
            cl, common_tasks, run_task_safely, counts_by_group = counts_by_group,
            cfg = cfg, inner_cores = 1L, progress_file = progress_file, chunk.size = 1L)
        outcomes <- c(outcomes, common_out)
        parallel::stopCluster(cl)
    }

    outcome_table <- do.call(rbind, lapply(outcomes, as.data.frame, stringsAsFactors = FALSE))
    failed <- outcome_table[outcome_table$status == "failed", , drop = FALSE]
    write_tsv(failed, out("failed_tasks.tsv"))
    message(sprintf("[%s] Fits finished: %d ok, %d failed. Aggregating.",
                    utc_now(), sum(outcome_table$status != "failed"), nrow(failed)))
    aggregate_results(tasks, cfg, root)
    final_status <- if (nrow(failed)) "completed_with_failures" else "completed"
    message(sprintf("[%s] %s. Results: %s", utc_now(), final_status, root))
    invisible(TRUE)
}

# 只有用 Rscript 直接运行时才启动；source() 载入时不运行，便于单独测试函数
if (sys.nframe() == 0L) {
    ARGS <- commandArgs(trailingOnly = TRUE)
    if (any(ARGS %in% c("--help", "-h"))) {
        print_help()
    } else {
        CONFIG <- parse_arguments(CONFIG, ARGS)
        main(CONFIG)
    }
}
