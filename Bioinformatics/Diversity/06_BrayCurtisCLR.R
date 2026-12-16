# R2m1. Figs. S3B and S3C and Table S11. Abundance-based sensitivity tests.
# Run with Rscript Bioinformatics/Diversity/pipeline.R from the repository root.

library(vegan)
library(ggsci)
library(ggplot2)
library(tidyverse)

#############################################################
# Supplementary Fig. S3B-C
# B: Bray-Curtis NMDS
# C: CLR/Aitchison PCoA
#############################################################

set.seed(123)

#############################################################
# 1. Data input

dclassDF = read.table(file.path(input, 'samplesGroup.txt'), header = T,
                      sep = '\t', stringsAsFactors = F)

otuSampleDF = t(read.table(file.path(input, 'OTUtable.txt'), header = T,
                           sep = '\t', row.names = 1,
                           check.names = FALSE))

# Match sample order between OTU table and metadata
common.samples = rownames(otuSampleDF)[rownames(otuSampleDF) %in% dclassDF$SampleID]

otuSampleDF = otuSampleDF[common.samples, , drop = FALSE]
dclassDF = dclassDF[match(common.samples, dclassDF$SampleID), , drop = FALSE]

# Remove all-zero samples and OTUs, if any
otuSampleDF = otuSampleDF[rowSums(otuSampleDF) > 0, , drop = FALSE]
dclassDF = dclassDF[match(rownames(otuSampleDF), dclassDF$SampleID), , drop = FALSE]

otuSampleDF = otuSampleDF[, colSums(otuSampleDF) > 0, drop = FALSE]

dclassDF$Group = factor(dclassDF$Group,
                        levels = c('D0', 'D1', 'D3', 'D5', 'D6', 'D7'))

#############################################################
# 2. Common theme, following 05_BinaryJaccard.R

mycols = pal_nejm()(6)

#############################################################
# 3. Helper functions for statistics

get_global_stats = function(dis, meta, distance.name) {

  ad = adonis2(dis ~ Group, data = meta, permutations = 999)
  an = anosim(dis, grouping = meta$Group, permutations = 999)
  mr = mrpp(dis, grouping = meta$Group, permutations = 999)

  bd = betadisper(dis, group = meta$Group)
  bd.test = permutest(bd, permutations = 999)

  out = data.frame(
    Distance = distance.name,
    Test = c('PERMANOVA', 'ANOSIM', 'MRPP', 'Beta-dispersion'),
    Statistic = c(ad$F[1],
                  an$statistic,
                  mr$A,
                  bd.test$tab[1, 'F']),
    R2 = c(ad$R2[1],
           NA,
           NA,
           NA),
    P = c(ad$`Pr(>F)`[1],
          an$signif,
          mr$Pvalue,
          bd.test$tab[1, 'Pr(>F)']),
    stringsAsFactors = FALSE
  )

  return(out)
}

pairwise_permanova = function(dis, meta, distance.name) {

  dis.mat = as.matrix(dis)
  gps = levels(meta$Group)
  pair.list = combn(gps, 2, simplify = FALSE)

  out = map_df(pair.list, function(x) {

    idx = meta$Group %in% x
    sub.dis = as.dist(dis.mat[idx, idx])
    sub.meta = droplevels(meta[idx, , drop = FALSE])

    ad = adonis2(sub.dis ~ Group, data = sub.meta, permutations = 999)

    data.frame(
      Distance = distance.name,
      Group1 = x[1],
      Group2 = x[2],
      F = ad$F[1],
      R2 = ad$R2[1],
      P = ad$`Pr(>F)`[1],
      stringsAsFactors = FALSE
    )
  })

  out$P.adj.BH = p.adjust(out$P, method = 'BH')

  return(out)
}

#############################################################
# 4. Fig. S3B: Bray-Curtis NMDS
# Abundance-sensitive ordination

otuRelDF = decostand(otuSampleDF, method = 'total')

bray.dis = vegdist(otuRelDF, method = 'bray')

nmds.bray = metaMDS(bray.dis,
                    k = 2,
                    trymax = 100,
                    wascores = TRUE)

bray.scores = as.data.frame(scores(nmds.bray))
bray.df = data.frame(bray.scores,
                     dclass = dclassDF$Group,
                     SampleID = dclassDF$SampleID)

head(bray.df)

write.csv(bray.df, "FigS3B_BrayCurtis_scores.csv", row.names = FALSE)
source(file.path(root, "Supplementary_Fig_S3/FigS3B_BrayCurtis.R"), local = TRUE, encoding = "UTF-8")


#############################################################
# 5. Fig. S3C: CLR/Aitchison PCoA
# Compositional-aware ordination
#
# Aitchison distance = Euclidean distance on CLR-transformed abundance.
# Zero values are handled by adding a pseudocount before CLR transformation.
#############################################################

pseudo.count = 0.5

clr_fun = function(x) {
  x = x + pseudo.count
  x = x / sum(x)
  lx = log(x)
  return(lx - mean(lx))
}

otuCLRDF = t(apply(otuSampleDF, 1, clr_fun))

ait.dis = dist(otuCLRDF, method = 'euclidean')

pcoa.ait = cmdscale(ait.dis,
                    k = 2,
                    eig = TRUE)

ait.scores = as.data.frame(pcoa.ait$points)
colnames(ait.scores) = c('PCoA1', 'PCoA2')

eig = pcoa.ait$eig
eig.pos = eig[eig > 0]
eig.percent = round(eig.pos / sum(eig.pos) * 100, 1)

ait.df = data.frame(ait.scores,
                    dclass = dclassDF$Group,
                    SampleID = dclassDF$SampleID)

head(ait.df)

write.csv(ait.df, "FigS3C_Aitchison_scores.csv", row.names = FALSE)
source(file.path(root, "Supplementary_Fig_S3/FigS3C_Aitchison.R"), local = TRUE, encoding = "UTF-8")


#############################################################
# 6. Global tests and pairwise PERMANOVA
# These results can be added to Table S11.

global.stats = bind_rows(
  get_global_stats(bray.dis, dclassDF, 'Bray-Curtis'),
  get_global_stats(ait.dis, dclassDF, 'CLR/Aitchison')
)

pairwise.stats = bind_rows(
  pairwise_permanova(bray.dis, dclassDF, 'Bray-Curtis'),
  pairwise_permanova(ait.dis, dclassDF, 'CLR/Aitchison')
)

ordination.info = data.frame(
  Distance = c('Bray-Curtis', 'CLR/Aitchison'),
  Ordination = c('NMDS', 'PCoA'),
  Diagnostic1 = c(paste0('Stress = ', round(nmds.bray$stress, 2)),
                  paste0('PCoA1 = ', eig.percent[1], '%')),
  Diagnostic2 = c('trymax = 100',
                  paste0('PCoA2 = ', eig.percent[2], '%')),
  ZeroHandling = c('Not applicable',
                   paste0('Pseudocount = ', pseudo.count, ' before CLR')),
  stringsAsFactors = FALSE
)

write.csv(global.stats,
          'Sup_Fig_S3_GlobalStats.csv',
          row.names = FALSE)

write.csv(pairwise.stats,
          'Sup_Fig_S3_PairwisePERMANOVA.csv',
          row.names = FALSE)

write.csv(ordination.info,
          'Sup_Fig_S3_OrdinationInfo.csv',
          row.names = FALSE)
