############################################################################
# Figures 2A, 2C, 2D(i, ii), and 2E

library(ggplot2)
library(ggsci)
library(vegan)
library(ape)
library(tidyverse)
library(scales)
library(patchwork)

# Figure 2A uses rounded-down mean read counts with a lower limit of one.
# Use the same fitted profile as the main entry scenarios.
fit = read.delim(file.path(OUT, "RankAbundanceFit_D0pool.txt"))
rk.abund = fit$observed
rk.Broken = fit$Brokenstick
rk.preempt = fit$preemption
rk.lognormal = fit$lognormal
rk.zipf = fit$zipf
rk.zipfbrot = fit$Mandelbrot
rk.lens = c(length(rk.abund), length(rk.Broken),
            length(rk.preempt), length(rk.lognormal),
            length(rk.zipf), length(rk.zipfbrot))
if (length(unique(rk.lens)) == 1) {
  orders = rep(1:length(rk.abund), 6)
  values = c(rk.abund, rk.Broken, rk.preempt, rk.lognormal, rk.zipf, rk.zipfbrot)
  kinds = c(rep('Observed', length(rk.abund)),
            rep('Brokenstick', length(rk.Broken)),
            rep('Niche-preemption', length(rk.preempt)),
            rep('Log-Normal', length(rk.lognormal)),
            rep('Zipf', length(rk.zipf)),
            rep('Zipf-Mandelbrot', length(rk.zipfbrot)))
  rk.df = data.frame(orders, values, kinds)
}
rk.dfsub = rk.df[rk.df$kinds %in% c("Observed", "Zipf-Mandelbrot"), ]
p = ggplot(rk.dfsub, aes(x = log10(orders), y = log10(values), color = kinds)) +
  geom_line(linewidth = 1, alpha = 0.6 ) +
  scale_color_nejm() +
  scale_y_continuous() +
  coord_cartesian(xlim = c(0, 3.4), ylim = c(0, 3.7)) +
  labs(x = expression(paste('log'[10] ,'(rank)')),
       y = expression(paste('log'[10] ,'(abundance)')),
       colour = NULL) +
  theme( panel.background = element_rect(fill="white",color="black", linewidth = 0.5),
         panel.grid = element_blank(),
         plot.title = element_text(size = 10),
         # legend.position = "right",
         legend.position = "inside", legend.position.inside = c(.33, .28),
         legend.background = element_blank(),
         legend.text = element_text(size = 8),
         legend.key = element_blank())

ggsave(file.path(OUT, "Figure_2A.pdf"), p , width = 3, height = 2.2 )

############################################################################
# Figure 2C. PERMANOVA for the D0 source pool
s1 = read.delim(file.path(OUT, "TableS4_sheet1_D0pool.tsv"), check.names = FALSE, encoding = "UTF-8")
DL = c("D1", "D3", "D5", "D6", "D7")
CODES = paste0("C", 1:7)
treatment_order = c("D1", "D3", "D5", "D6", "D7")
strategy_order = c("Random_select", "Observed_probability", "Brokenstick", "Preemption", "Lognormal", "Zipf", "Mandelbrot")
LAB = c(C1 = "Random select", C2 = "Observed probability", C3 = "Broken-stick", C4 = "Preemption",
         C5 = "Lognormal", C6 = "Zipf", C7 = "Zipf-Mandelbrot")

dfStat = data.frame(Group = s1[[1]], code = names(LAB)[match(s1[[2]], LAB)],
                    permanova_R2 = s1[["PERMANOVA R²"]]) %>%
  mutate(Simulation_Strategy = strategy_order[match(code, CODES)],
         Group = factor(Group, levels = treatment_order),
         Simulation_Strategy = factor(Simulation_Strategy, levels = strategy_order)) %>%
  group_by(Group) %>%
  mutate(Rank_by_PERMANOVA_R2 = rank(permanova_R2, ties.method = "min"),
         Closest_strategy = Rank_by_PERMANOVA_R2 == 1) %>%
  ungroup()
stopifnot(min(dfStat$permanova_R2) >= 0.08, max(dfStat$permanova_R2) <= 0.43)
write.table(dfStat %>% arrange(Group, Simulation_Strategy) %>%
              transmute(`Dilution treatment` = Group, `Simulated founder-entry scenario` = LAB[code],
                        `PERMANOVA R²` = round(permanova_R2, 6), `Shown in Fig. 2C` = sprintf("%.3f", permanova_R2),
                        `Rank by PERMANOVA R²` = Rank_by_PERMANOVA_R2, `Boxed in Fig. 2C` = Closest_strategy),
            file.path(OUT, "Fig2C_values.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
fill_scale = function(...) scale_fill_gradientn(
  colours = c("#fff7ec", "#fdd49e", "#fc8d59", "#d7301f", "#7f0000"),
  values  = scales::rescale(c(0.08, 0.15, 0.23, 0.32, 0.43)),
  limits  = c(0.08, 0.43),
  breaks  = c(0.10, 0.20, 0.30, 0.40),
  name    = expression(PERMANOVA~italic(R)^2), ...)
lab_comp = c("Random select", "Obs. prob.", "Brokenstick", "Preemption", "Lognormal", "Zipf", "Mandelbrot")
p2c = ggplot(dfStat, aes(x = Simulation_Strategy, y = Group, fill = permanova_R2)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_tile(data = dfStat %>% filter(Closest_strategy), fill = NA,
            color = "black", linewidth = 0.8, width = 0.92, height = 0.85) +
  geom_text(aes(label = sprintf("%.3f", permanova_R2), colour = permanova_R2 > 0.28),
            size = 2.7, show.legend = FALSE) +
  labs(x = NULL, y = "Dilution",
       caption = expression(atop(textstyle("Lower PERMANOVA" ~ italic(R)^2 ~ "indicates closer"),
                                 textstyle("agreement with observed communities.")))) +
  scale_x_discrete(limits = strategy_order, labels = lab_comp) +
  scale_y_discrete(limits = rev(treatment_order)) +
  scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white")) +
  fill_scale(guide = guide_colorbar(title.position = "top", title.hjust = 0.5, direction = "horizontal",
                                    barwidth = unit(27, "mm"), barheight = unit(1.8, "mm"),
                                    ticks.colour = "black", frame.colour = NA)) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
        plot.background = element_blank(),
        axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, color = "black", size = 10),
        axis.text.y = element_text(color = "black", size = 11),
        axis.title.y = element_text(color = "black", size = 11),
        legend.title = element_text(size = 9),
        legend.text = element_text(size = 9),
        legend.position = "bottom",
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"),
        legend.background = element_blank(),
        plot.caption = element_text(hjust = 0.5, size = 8.5, colour = "black", lineheight = 0.95),
        plot.margin = margin(3, 4, 2, 24))
## laid-out panels use cairo_pdf: the default pdf() device draws every "-" in text as a minus sign ("Broken-stick")
ggsave(file.path(OUT, "Fig2C_panel.pdf"), p2c, width = 3.4, height = 2.45, device = cairo_pdf)

############################################################################
# Figure 2D(i, ii). Relative abundance is computed within samples.
otu = read.delim(file.path(IN, "OTUtable.txt"), row.names = 1)
ra_raw = data.frame(OTUID = rownames(otu), sweep(as.matrix(otu), 2, colSums(otu), "/"))
write.table(ra_raw, file.path(OUT, "RelativeAbundance.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
#  Parameters
dominance_cutoff = 0.001
detect_cutoff = 0

treat_levels = c("D0", "D1", "D3", "D5", "D6", "D7")

group_cols = c( "Abundant OTUs" = "#0072B2", "Rare OTUs"     = "#D55E00" )

heat_cols = c( "#f7fcf0", "#ccebc5", "#7bccc4", "#2b8cbe", "#084081" )

theme_pub = theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 10, hjust = 0),
        axis.text = element_text(color = "black", size = 8),
        axis.title = element_text(color = "black", size = 8),
        strip.background = element_rect(fill = "grey95", color = NA),
        strip.text = element_text(face = "bold", size = 8),
        legend.position = "bottom",
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 8)  )

ra_long = ra_raw %>%
  pivot_longer(cols = -OTUID,
               names_to = "SampleID",
               values_to = "RelAbund" ) %>%
  mutate(RelAbund = as.numeric(RelAbund),
         Treatment = stringr::str_extract(SampleID, "^D[0-9]"),
         Treatment = factor(Treatment, levels = treat_levels) ) %>%
  filter(!is.na(Treatment))

sample_info = ra_long %>%
  distinct(SampleID, Treatment) %>%
  count(Treatment)

print(sample_info)

###########################################

otu_class = ra_long %>%
  filter(Treatment == "D0") %>%
  group_by(OTUID) %>%
  summarise(mean_RA_D0 = mean(RelAbund, na.rm = TRUE),
            occ_D0 = mean(RelAbund > detect_cutoff, na.rm = TRUE),
            .groups = "drop"  ) %>%
  mutate(OTU_group = case_when(mean_RA_D0 >= dominance_cutoff ~ "Abundant OTUs",
                               mean_RA_D0 > detect_cutoff & mean_RA_D0 < dominance_cutoff ~ "Rare OTUs",
                               TRUE ~ "Absent in D0"  )  )

otu_class_count = otu_class %>%
  count(OTU_group)

print(otu_class_count)

# -----------------------------------

ra_focus = ra_long %>%
  inner_join(otu_class %>%
               filter(OTU_group %in% c("Abundant OTUs", "Rare OTUs")) %>%
               select(OTUID, OTU_group, mean_RA_D0, occ_D0),
             by = "OTUID"  ) %>%
  mutate(OTU_group = factor(OTU_group,levels = c("Abundant OTUs", "Rare OTUs")  )  )

group_n = ra_focus %>%
  distinct(OTUID, OTU_group) %>%
  count(OTU_group)

group_labs = setNames( paste0(group_n$OTU_group, " (", group_n$n, ")"),  group_n$OTU_group )

print(group_n)

# ---------------------------------------

pseudo = min(ra_focus$RelAbund[ra_focus$RelAbund > detect_cutoff], na.rm = TRUE) / 2

otu_treat = ra_focus %>%
  group_by(OTUID, OTU_group, Treatment) %>%
  summarise(n_replicates = n(),
            occupancy = mean(RelAbund > detect_cutoff, na.rm = TRUE),
            retained = any(RelAbund > detect_cutoff, na.rm = TRUE),
            mean_RA = mean(RelAbund, na.rm = TRUE),
            median_RA_present = if (sum(RelAbund > detect_cutoff, na.rm = TRUE) > 0) {
              median(RelAbund[RelAbund > detect_cutoff], na.rm = TRUE)
            } else {  0  },
            .groups = "drop" )

d0_base = otu_treat %>%
  filter(Treatment == "D0") %>%
  select( OTUID, median_RA_D0 = median_RA_present, occupancy_D0 = occupancy  )

otu_treat = otu_treat %>%
  left_join(d0_base, by = "OTUID") %>%
  mutate(log10_shift_vs_D0 = log10(median_RA_present + pseudo) - log10(median_RA_D0 + pseudo)   )

# -------------------------------------------
# Panel D-i：retained OTU proportion
retention_df = otu_treat %>%
  group_by(OTU_group, Treatment) %>%
  summarise( retained_OTUs = sum(retained), total_OTUs = n_distinct(OTUID),
             retained_prop = retained_OTUs / total_OTUs,
             mean_occupancy = mean(occupancy), .groups = "drop")

p_retention = ggplot(retention_df, aes(x = Treatment, y = retained_prop, group = OTU_group, color = OTU_group ) ) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.2) +
  scale_color_manual(values = group_cols, name = NULL) +
  scale_y_continuous( labels = percent_format(accuracy = 1),
                      limits = c(0, 1),
                      expand = expansion(mult = c(0.02, 0.05))) +
  labs(title = "i. Retention of D0-defined OTUs", x = NULL, y = "Retained OTUs (%)" ) +
  theme_pub

# -------------------------------------------------
# Panel D-ii：occupancy class heatmap
occ_levels = c( "Lost\n(0)", "Transient\n(0–0.25]", "Intermediate\n(0.25–0.50]",
                "High\n(0.50–<1.00)", "Persistent\n(1.00)")

heat_occ = otu_treat %>%
  mutate(Occupancy_class = case_when(occupancy == 0 ~ "Lost\n(0)",
                                     occupancy > 0 & occupancy <= 0.25 ~ "Transient\n(0–0.25]",
                                     occupancy > 0.25 & occupancy <= 0.50 ~ "Intermediate\n(0.25–0.50]",
                                     occupancy > 0.50 & occupancy < 1 ~ "High\n(0.50–<1.00)",
                                     occupancy == 1 ~ "Persistent\n(1.00)"),
         Occupancy_class = factor(Occupancy_class, levels = occ_levels) ) %>%
  count(OTU_group, Treatment, Occupancy_class, name = "n") %>%
  group_by(OTU_group, Treatment) %>%
  mutate( total = sum(n), prop = n / total) %>%
  ungroup() %>%
  complete( OTU_group, Treatment, Occupancy_class, fill = list(n = 0, prop = 0) )

p_occ_heat = ggplot( heat_occ, aes(x = Treatment, y = Occupancy_class, fill = prop)) +
  geom_tile(color = "white", linewidth = 0.35) +
  facet_wrap( ~ OTU_group, nrow = 1, labeller = as_labeller(group_labs)) +
  scale_fill_gradientn( colors = heat_cols,
                        labels = percent_format(accuracy = 1),
                        name = "Proportion\nof OTUs") +
  scale_y_discrete(drop = FALSE, labels = function(x) sub("\n.*", "", x)) +
  labs( title = "ii. Shift from persistent to transient/lost states", x = NULL, y = "Occupancy class") +
  theme_pub +
  theme(panel.spacing = unit(0.8, "lines") )

ggsave(file.path(OUT, "Fig2D_i_ii.pdf"), p_retention / p_occ_heat +
       plot_layout(heights = c(0.9, 1.35)), width = 4.4, height = 4, device = cairo_pdf)
write_csv(retention_df, file.path(OUT, "Fig2D_retention_summary.csv"))
write_csv(heat_occ, file.path(OUT, "Fig2D_occupancy_class_summary.csv"))
write_csv(otu_treat, file.path(OUT, "Fig2D_OTU_treatment_summary.csv"))

# Figure 2E
#
# the distribution of shared/unique OTUs via UpSet
#

otu = read_tsv(file.path(IN, "OTUtable.txt"), show_col_types = FALSE)

sample_groups = list(D0 = grep("^D0", colnames(otu), value = TRUE),
                     D1 = grep("^D1", colnames(otu), value = TRUE),
                     D3 = grep("^D3", colnames(otu), value = TRUE),
                     D5 = grep("^D5", colnames(otu), value = TRUE),
                     D6 = grep("^D6", colnames(otu), value = TRUE),
                     D7 = grep("^D7", colnames(otu), value = TRUE) )
set_names = names(sample_groups)

## Convert OTU abundance to treatment-level presence/absence
## min_replicates = 1 ; min_replicates = 2, test it in Supplementary sensitivity analysis。
min_replicates = 1

otu_num = otu %>%
  mutate( across( .cols = -OTUID, .fns = ~ as.numeric(.x) ) )
otu_sets = tibble(OTUID = otu_num$OTUID)

for (g in set_names) {
  cols = sample_groups[[g]]
  otu_sets[[g]] = rowSums(otu_num[, cols] > 0, na.rm = TRUE) >= min_replicates
}

## delete absent OTU in all treatment
otu_sets = otu_sets %>%
  filter(if_any(all_of(set_names), ~ .x))

## treatment-level presence/absence table
write_csv( otu_sets, file.path(OUT, "Figure2E_OTU_treatment_presence_absence.csv") )

## Set sizes: number of OTUs detected in each treatment
set_sizes = otu_sets %>%
  summarise(across(all_of(set_names), ~ sum(.x))) %>%
  pivot_longer( cols = everything(), names_to = "Treatment", values_to = "Set_size"
  ) %>%
  mutate(Treatment = factor(Treatment, levels = rev(set_names)) )
write_csv(set_sizes, file.path(OUT, "Figure2E_set_sizes.csv"))

## Compute exact intersection sizes
intersection_table = otu_sets %>%
  group_by(across(all_of(set_names))) %>%
  summarise( Intersection_size = n(), OTUs = paste(OTUID, collapse = ";"), .groups = "drop"  )

## remove Null intersection
intersection_table = intersection_table %>%
  mutate( Degree = rowSums(across(all_of(set_names)))  ) %>%
  filter(Degree > 0)

## create intersection label
intersection_table$Intersection_label = apply( intersection_table[, set_names], 1,
                                               function(x) { paste(set_names[as.logical(x)], collapse = "&") } )

## mark shared and specific
intersection_table = intersection_table %>%
  mutate( Shared_by_all = Degree == length(set_names), Unique_to_one = Degree == 1 ) %>%
  arrange(desc(Intersection_size))

## export intersection table
write_csv( intersection_table, file.path(OUT, "Figure2E_all_intersections.csv") )

## ---------------------------------------------------------
## Select intersections for main Figure 2E

## Main show top_n intersection，
## 1)  shared in six
## 2) specific respectively
top_n = 20

top_intersections = intersection_table %>%
  arrange(desc(Intersection_size)) %>%
  slice_head(n = top_n)

must_keep = intersection_table %>%
  filter(Shared_by_all | Unique_to_one)

plot_intersections = bind_rows(top_intersections, must_keep) %>%
  distinct(Intersection_label, .keep_all = TRUE) %>%
  arrange(desc(Intersection_size), desc(Degree))

plot_intersections = plot_intersections %>%
  mutate( Intersection_id = row_number(), Intersection_id = factor(Intersection_id, levels = Intersection_id) )

## export the showed intersection in visualization
write_csv( plot_intersections, file.path(OUT, "Figure2E_main_plot_intersections.csv") )

## ---------------------------------------------------------
## Prepare matrix data for UpSet plot

matrix_dat = plot_intersections %>%
  select(Intersection_id, Intersection_label, all_of(set_names)) %>%
  pivot_longer( cols = all_of(set_names), names_to = "Treatment", values_to = "Present"  ) %>%
  mutate(Treatment = factor(Treatment, levels = rev(set_names)),
         Intersection_id = factor( Intersection_id, levels = plot_intersections$Intersection_id ) )

## link present point
line_dat = matrix_dat %>%
  filter(Present) %>%
  group_by(Intersection_id) %>%
  mutate(n_present = n()) %>%
  ungroup() %>%
  filter(n_present > 1)

## Plot: intersection size barplot
p_intersection = ggplot( plot_intersections, aes(x = Intersection_id, y = Intersection_size) ) +
  geom_col( fill = "#4C78A8", width = 0.75  ) +
  # geom_text( aes(label = Intersection_size), vjust = -0.25, size = 2.8  ) +
  labs(y = "Intersection size (OTUs)", x = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))  ) +
  theme_bw() +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 8, color = "black"),
        axis.ticks.x = element_blank(),
        # axis.title.y = element_text(size = 10),
        plot.margin = margin(2, 2, 0, 2, unit = "mm"))

## Plot: UpSet combination matrix
p_matrix = ggplot( matrix_dat, aes(x = Intersection_id, y = Treatment) ) +
  ## lines connecting present sets
  geom_line( data = line_dat, aes(group = Intersection_id), color = "black", linewidth = 0.45  ) +
  ## absent points
  geom_point( data = matrix_dat %>% filter(!Present), shape = 21, size = 2.6,
              fill = "#E0E0E0", color = "#BDBDBD", stroke = 0.4) +
  ## present points
  geom_point( data = matrix_dat %>% filter(Present), shape = 21, size = 2.8,
              fill = "#1F78B4", color = "black", stroke = 0.45) +
  labs( x = NULL, y = NULL ) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = 10, color = "black"),
        plot.margin = margin(0, 2, 2, 2, unit = "mm"))

## Plot: total OTUs per treatment as inset
## put into right-top
set_sizes_inset = set_sizes %>%
  mutate(Treatment = factor(Treatment, levels = set_names)  )

p_setsize_inset = ggplot( set_sizes_inset, aes(x = Treatment, y = Set_size )) +
  geom_col( fill = "#9ECAE1", width = 0.7   ) +
  # geom_text( aes(label = Set_size), angle = 90, vjust = -0.25, size = 2.2  ) +
  labs( x = NULL, y = "Total OTUs\nper dilution group"  ) +
  scale_y_continuous( position = "left") +
  theme_bw(base_size = 7) +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.x = element_text( size = 10, angle = 0, color = "black" ),
        axis.text.y = element_text(size = 8, color = "black"),
        # axis.text.y = element_text(angle = 90, hjust = 0.5, vjust = 1,size = 10, color = "black"),
        axis.ticks = element_line(linewidth = 0.25),
        axis.title.y = element_text(size = 10, color = "black" ) ,
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4)   )

## Add inset into intersection-size barplot
p_intersection_inset = p_intersection +
  inset_element( p_setsize_inset, left = 0.2, bottom = 0.20, right = 0.98, top = 0.95, align_to = "panel"   )

## Combine intersection bars and matrix
p_upset_inset = p_intersection_inset / p_matrix +
  plot_layout(heights = c(2.6, 1.15))

ggsave(file.path(OUT, "Figure2E_UpSet_main_with_inset.pdf"), p_upset_inset, width = 4, height = 3.3, device = cairo_pdf)
