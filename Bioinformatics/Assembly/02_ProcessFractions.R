# coding: utf-8
##########################################################################
# Fig. 4A-D. Process fractions across pairs of bottles in each treatment.
# Printed fractions are percentages. Standard errors are descriptive.
##########################################################################

library(ggplot2)
library(ggsci)
library(ggrepel)
library(reshape2)
library(doBy)
library(dplyr)
library(tidyr)
library(stringr)

if (!exists("IN", inherits = FALSE)) IN = "Bioinformatics/Assembly/Data"
if (!exists("OUT", inherits = FALSE)) OUT = "results/_work/Assembly"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
set.seed(20261216)

eachTurnover = read.csv(file.path(IN, 'PD.ProcessImportance_EachTurnover.csv'))

eachTurnover$samp1 = substr(eachTurnover$samp1, 1, 2)
eachTurnover$samp2 = substr(eachTurnover$samp2, 1, 2)

eachTurnoverSub = eachTurnover[eachTurnover$samp1 == eachTurnover$samp2, ]

eachTurnoverSub = eachTurnoverSub[, c("samp2", "HeS", "HoS", "DL", "HD", "DR")]
colnames(eachTurnoverSub)[1] = "Group"

write.csv(eachTurnoverSub, file.path(OUT, "PDiCAMP_processGroup.csv"), row.names = F)

#######################################

## Treatment order
treatment_order = c("D0", "D1", "D3", "D5", "D6", "D7")

dat = eachTurnoverSub %>%
  mutate(
    Group = factor(Group, levels = treatment_order),
    Dilution_strength = case_when(
      Group == "D0" ~ 0,
      Group == "D1" ~ 1,
      Group == "D3" ~ 3,
      Group == "D5" ~ 5,
      Group == "D6" ~ 6,
      Group == "D7" ~ 7
    )
  )

## Optional check: process contributions should sum to ~1
dat = dat %>%
  mutate(Process_sum = HeS + HoS + DL + HD + DR)

stopifnot(nrow(dat) == 2122, !anyNA(dat), all(abs(dat$Process_sum - 1) < 1e-10))

## ---------------------------------------------------------
## 2. Convert to long format

process_long = dat %>%
  select(Group, Dilution_strength, HeS, HoS, DL, HD, DR) %>%
  pivot_longer(
    cols = c(HeS, HoS, DL, HD, DR),
    names_to = "Process_code",
    values_to = "Contribution"
  ) %>%
  mutate(
    Process = recode(
      Process_code,
      HoS = "Homogeneous selection",
      HeS = "Heterogeneous selection",
      DL  = "Dispersal limitation",
      HD  = "Homogenizing dispersal",
      DR  = "Drift"
    ),
    Process = factor(
      Process,
      levels = c(
        "Homogeneous selection",
        "Heterogeneous selection",
        "Dispersal limitation",
        "Homogenizing dispersal",
        "Drift"
      )
    )
  )

## ---------------------------------------------------------
## 3. Summary statistics

process_summary = process_long %>%
  group_by(Group, Dilution_strength, Process, Process_code) %>%
  summarise(
    Mean = mean(Contribution, na.rm = TRUE),
    SD = sd(Contribution, na.rm = TRUE),
    N = n(),
    SE = SD / sqrt(N),
    .groups = "drop"
  ) %>%
  mutate(
    Mean_percent = Mean * 100,
    SE_percent = SE * 100
  )

write.csv(process_summary, file.path(OUT, "Figure4ABC_iCAMP_process_summary.csv"), row.names = F)

## Wide summary for panel C
state_summary = process_summary %>%
  select(Group, Dilution_strength, Process_code, Mean_percent, SE_percent) %>%
  pivot_wider(
    names_from = Process_code,
    values_from = c(Mean_percent, SE_percent)
  ) %>%
  arrange(Dilution_strength)

write.csv(state_summary, file.path(OUT, "Figure4C_state_space_summary.csv"), row.names = F)

## ---------------------------------------------------------
## Panel C. Sum of selection terms and sum of dispersal and drift terms
## Sum process fractions within each pair before computing the error bars.
## The two totals are complements. The same bottle can occur in many pairs.
pair_se = function(x) 100 * sd(x) / sqrt(length(x))
pair_errors = eachTurnoverSub %>%
  group_by(Group) %>%
  summarise(SE_Deterministic = pair_se(HoS + HeS),
            SE_Stochastic = pair_se(DL + HD + DR),
            SE_DL_DR = pair_se(DL + DR), .groups = "drop")
stopifnot(all(abs(pair_errors$SE_Deterministic - pair_errors$SE_Stochastic) < 1e-10))
dat = state_summary

state_dat = dat %>%
  mutate(
    Group = factor(Group, levels = treatment_order),
    ## Deterministic contribution
    Deterministic = Mean_percent_HoS + Mean_percent_HeS,
    ## Stochastic / dispersal-related contribution
    Stochastic = Mean_percent_DL + Mean_percent_HD + Mean_percent_DR,
    ## Difference: positive values mean deterministic > stochastic
    Deterministic_minus_Stochastic = Deterministic - Stochastic,
    SE_Deterministic = pair_errors$SE_Deterministic[match(Group, pair_errors$Group)],
    SE_Stochastic = pair_errors$SE_Stochastic[match(Group, pair_errors$Group)],
    Regime = ifelse(
      Deterministic > Stochastic,
      "Deterministic > stochastic",
      "Stochastic > deterministic"
    )
  ) %>%
  arrange(Dilution_strength)

hes_summary = eachTurnoverSub %>%
  group_by(Group) %>%
  summarise(N_pairs = n(), Mean_HeS_percent = 100 * mean(HeS),
            Pairs_above_20_percent = 100 * mean(HeS > 0.20), .groups = "drop")
write.csv(hes_summary, file.path(OUT, "Figure4A_HeS_pairs.csv"), row.names = FALSE)

write.csv(state_dat, file.path(OUT, "Figure4C_deterministic_stochastic_state_summary.csv"), row.names = F)

## ---------------------------------------------------------
## Panel D. Selection and ranking of bins

# filter Bins by diff-taxs
binTaxDF = read.table(file.path(IN, 'PD.Bin_TopTaxon.csv'), header = T, sep = ',', stringsAsFactors = F)
binsDF.f = binTaxDF[, c("Bin", "TopTaxon.Family", "TopTaxon.Phylum")]
colnames(binsDF.f) = c("Bins", "Family", "Phylum")

binContriDF = read.table(file.path(IN, 'PD.BinContributeToProcess_EachGroup.csv'),
                         header = T, sep = ',', stringsAsFactors = F)
binContriDF = binContriDF[ !(str_detect(binContriDF$Group, "_vs_")) , 3:ncol(binContriDF)]
colnames(binContriDF)[3:ncol(binContriDF)] = paste0('Bin', 1:(ncol(binContriDF) - 2))
binContriDF = binContriDF[binContriDF$Process %in% c('DL', 'DR', 'HoS') , ]

binContriDFmelt = reshape2::melt(binContriDF, variable.name = 'Bins',
                       measure.vars = colnames(binContriDF)[3:ncol(binContriDF)] )
binContriDFsum = summaryBy(.~Group+Bins+Process, data = binContriDFmelt, FUN = mean)

#######################################
# select Top Bins

binSum = summaryBy(.~Bins, data = binContriDFmelt, FUN = sum)
binSum = binSum[order(binSum$value.sum, decreasing = T), ]
topBins = binSum$Bins[1:10]

###################

binConDF = merge(binContriDFsum, binsDF.f, by = 'Bins', all.x = T)
binConDF = binConDF[order(binConDF$value.mean, decreasing = T), ]

# ------------------------------
binConDF$Rank_within_group_process = ave(
  binConDF$value.mean,
  binConDF$Group,
  binConDF$Process,
  FUN = function(x) rank(-x, ties.method = "min")
)
# --------------------------------

binConDF.filt = binConDF[binConDF$Family != 'uncultured' &
                           binConDF$Process != 'HD' &
                           binConDF$Family != 'uncultured__bacterium' &
                           binConDF$Bins %in% topBins, ]
###################

binConDF.filtCut = binConDF.filt[binConDF.filt$value.mean > 0.01 , ]
binConDF.filtCut$Family = gsub('__', '_',binConDF.filtCut$Family)
binConDF.filtCut$value.mean = log10(100*binConDF.filtCut$value.mean)
binConDF.filtCut$Family = paste0(binConDF.filtCut$Family, " ", binConDF.filtCut$Bins)

write.csv(binConDF.filtCut, file.path(OUT, "Figure4D_plotted_segments.csv"), row.names = FALSE)
