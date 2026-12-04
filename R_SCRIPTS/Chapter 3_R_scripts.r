Chapter 3 FIGURES AND STATISTICS

################################################################################
# FIGURE 3.2 (and Table A6)
################################################################################

#### GENERATING BARPLOT OF ALL PHYLA FROM ALL SAMPLES

#Load libraries
library(ggplot2)
library(reshape2)
library(forcats)
library(ggh4x)   # install.packages("ggh4x") if needed - nested strips (time > location)

#Read in data (check.names = FALSE keeps "Deinococcus-Thermus", "WPS-2" and "Minor phyla" as written)
data <- read.csv(file = "Phyla.txt", header = T, sep = "\t", check.names = FALSE)
groups <- read.csv(file = "Grouping_info.txt", header = T, sep = "\t", check.names = FALSE)

#Remove any blank rows at the end of the files
data <- data[data$Sample != "", ]
groups <- groups[groups$Sample != "", ]

#Rename phyla to current names (same names as Table A2 and Table A6)
#Phyla with a combined relative abundance < 1% across all samples are grouped as "Other phyla"
new_names <- c(
  "Cyanobacteria"         = "Cyanobacteriota",
  "Bacteroidetes"         = "Bacteroidota",
  "Proteobacteria"        = "Pseudomonadota",
  "Chloroflexi"           = "Chloroflexota",
  "Planctomycetes"        = "Planctomycetota",
  "Verrucomicrobia"       = "Verrucomicrobiota",
  "Actinobacteria"        = "Actinomycetota",
  "Firmicutes"            = "Bacillota",
  "Acidobacteria"         = "Acidobacteriota",
  "Bacteria_unclassified" = "Unclassified Bacteria",
  "Gemmatimonadetes"      = "Gemmatimonadota",
  "Omnitrophicaeota"      = "Candidatus Omnitrophota",
  "Nitrospirae"           = "Nitrospirota",
  "Spirochaetes"          = "Spirochaetota",
  "Dependentiae"          = "Candidatus Babelota",
  "Deinococcus-Thermus"   = "Deinococcota",
  "Armatimonadetes"       = "Armatimonadota",
  "Chlamydiae"            = "Chlamydiota",
  "Hydrogenedentes"       = "Candidatus Hydrogenedentota",
  "WPS-2"                 = "Vulcanimicrobiota (WPS-2)",
  "Elusimicrobia"         = "Elusimicrobiota",
  "Epsilonbacteraeota"    = "Campylobacterota",
  "Fusobacteria"          = "Fusobacteriota",
  "Kiritimatiellaeota"    = "Kiritimatiellota",
  "Calditrichaeota"       = "Calditrichota",
  "Rokubacteria"          = "Candidatus Methylomirabilota",
  "Tenericutes"           = "Mycoplasmatota",
  "Entotheonellaeota"     = "Candidatus Tectimicrobiota",
  "Fibrobacteres"         = "Fibrobacterota",
  "Latescibacteria"       = "Candidatus Latescibacterota",
  "Dadabacteria"          = "Candidatus Dadaibacteriota",
  "Zixibacteria"          = "Candidatus Zixiibacteriota",
  "Minor phyla"           = "Other phyla"
)
old <- colnames(data)[-1]
colnames(data)[-1] <- ifelse(old %in% names(new_names), new_names[old], old)

#convert data frame from a "wide" format to a "long" format
melted_data = melt(data, id = c("Sample"))

#Add Location and Time to each sample
melted_data <- merge(melted_data, groups, by = "Sample")

#Keep samples ordered the way they're ordered in the grouping file
melted_data$Sample <- factor(melted_data$Sample, levels = unique(groups$Sample))

#Strips: nascent microbialites = sampling time > location; Wall and Water = sample type > sampling time
time_long  <- c(Oct_2019 = "October 2019", Apr_2021 = "April 2021", Oct_2021 = "October 2021", Apr_2022 = "April 2022")
time_short <- c(Oct_2019 = "Oct 2019", Apr_2021 = "Apr 2021", Oct_2021 = "Oct 2021", Apr_2022 = "Apr 2022")
wall_water <- melted_data$Location %in% c("Wall", "Water")
melted_data$Group    <- ifelse(wall_water, melted_data$Location, time_long[melted_data$Time])
melted_data$Subgroup <- ifelse(wall_water, time_short[melted_data$Time], melted_data$Location)
melted_data$Group    <- factor(melted_data$Group, levels = c(time_long, "Wall", "Water"))
melted_data$Subgroup <- factor(melted_data$Subgroup, levels = c("West", "South", "East", time_short))

#Keep phyla in the order of the columns in Phyla.txt
melted_data$variable <- factor(melted_data$variable, levels = colnames(data)[-1])

#Phylum colours (main phyla keep the colours used in Chapter 2)
palette <- c(
  "Cyanobacteriota"              = "#1b7a1b",
  "Bacteroidota"                 = "#1f2f86",
  "Pseudomonadota"               = "#a11d1d",
  "Chloroflexota"                = "#f2d230",
  "Planctomycetota"              = "#f07c1e",
  "Verrucomicrobiota"            = "#d6338a",
  "Actinomycetota"               = "#9fd89a",
  "Bacillota"                    = "#b9a3dc",
  "Acidobacteriota"              = "#8c5a3c",
  "Unclassified Bacteria"        = "#7f3c8d",
  "Patescibacteria"              = "#f6c38f",
  "Gemmatimonadota"              = "#3cb7c4",
  "Candidatus Omnitrophota"      = "#4a90d9",
  "Nitrospirota"                 = "#11a579",
  "Spirochaetota"                = "#e68310",
  "Candidatus Babelota"          = "#80ba5a",
  "BRC1"                         = "#008695",
  "Deinococcota"                 = "#cf1c90",
  "Armatimonadota"               = "#f97b72",
  "Chlamydiota"                  = "#4b4b8f",
  "Candidatus Hydrogenedentota"  = "#a5aa99",
  "Vulcanimicrobiota (WPS-2)"    = "#e73f74",
  "Elusimicrobiota"              = "#3969ac",
  "Campylobacterota"             = "#f2b701",
  "Fusobacteriota"               = "#455a64",
  "Kiritimatiellota"             = "#d4e157",
  "Calditrichota"                = "#00bcd4",
  "Candidatus Methylomirabilota" = "#ff8a65",
  "Mycoplasmatota"               = "#5d4037",
  "Candidatus Tectimicrobiota"   = "#f8bbd0",
  "Fibrobacterota"               = "#827717",
  "Candidatus Latescibacterota"  = "#26a69a",
  "Candidatus Dadaibacteriota"   = "#ec407a",
  "FBP"                          = "#b2dfdb",
  "Candidatus Zixiibacteriota"   = "#c0ca33",
  "Other phyla"                  = "#8a8a8a"
)

#Generating plot
barplot = ggplot(melted_data, aes(x = Sample, fill = fct_rev(variable), y = value)) +
  geom_bar(stat = "identity", width = 1) +
  facet_nested(~ Group + Subgroup, scales = "free_x", space = "free_x",
               nest_line = element_line(colour = "black")) +
  theme(panel.background = element_blank(),
        axis.text.x = element_text(angle = 90, size = 5, colour = "black", vjust = 0.5, hjust = 1),
        axis.title.y = element_text(size = 10),
        axis.text.y = element_text(colour = "black", size = 9),
        strip.background = element_blank(),
        strip.text = element_text(size = 9, face = "bold"),
        panel.spacing.x = unit(0.1, "lines"),
        legend.position = "bottom",
        legend.title = element_blank(),
        legend.text = element_text(size = 7),
        legend.key.size = unit(0.3, "cm")) +
  scale_y_continuous(expand = c(0,0)) +
  scale_fill_manual(values = palette) +
  guides(fill = guide_legend(reverse = TRUE, ncol = 6)) +
  labs(x = "", y = "Relative Abundance (%)")

#Display plot
barplot

#Save plot (11 x 5.5 in = landscape page)
ggsave("Figure_3.2_phyla.pdf", barplot, width = 11, height = 5.5)


################################################################################
# FIGURE 3.3 (and Table A7)
################################################################################

#### GENERATING BUBBLE PLOT OF DOMINANT ORDERS (MEAN RELATIVE ABUNDANCE > 1%)

#Load libraries
library(tidyverse)
library(ggh4x)

#Read in data (skip the two header rows)
dat <- read.delim("Final_Orders.txt", header = FALSE, skip = 2, check.names = FALSE)
dat <- dat[, 1:19]

names(dat) <- c("Phylum", "Order",
                "West Oct_2019", "South Oct_2019", "East Oct_2019",
                "West Apr_2021", "South Apr_2021", "East Apr_2021",
                "West Oct_2021", "East Oct_2021",
                "West Apr_2022", "South Apr_2022", "East Apr_2022",
                "Wall Oct_2021", "Wall Apr_2022",
                "Water Oct_2019", "Water Apr_2021", "Water Oct_2021", "Water Apr_2022")

#Current phylum names (as in Figure 3.2 and Table A7)
phylum_names <- c("Cyanobacteria" = "Cyanobacteriota", "Bacteroidetes" = "Bacteroidota",
                  "Proteobacteria" = "Pseudomonadota", "Chloroflexi" = "Chloroflexota",
                  "Planctomycetes" = "Planctomycetota", "Actinobacteria" = "Actinomycetota",
                  "Verrucomicrobia" = "Verrucomicrobiota", "Firmicutes" = "Bacillota",
                  "Nitrospirae" = "Nitrospirota", "Acidobacteria" = "Acidobacteriota",
                  "Omnitrophicaeota" = "Candidatus Omnitrophota", "Patescibacteria" = "Patescibacteria")
dat$Phylum <- unname(phylum_names[dat$Phylum])

#Convert to long format and assign abundance ranges (no recalculation)
range_labels <- c("< 1%", "1 - 5%", "5 - 10%", "10 - 25%", "25 - 50%", "> 50%")
time_short   <- c(Oct_2019 = "Oct 2019", Apr_2021 = "Apr 2021", Oct_2021 = "Oct 2021", Apr_2022 = "Apr 2022")

df <- dat %>%
  pivot_longer(-c(Phylum, Order), names_to = "Group", values_to = "Abundance") %>%
  filter(Abundance > 0) %>%
  separate(Group, into = c("Location", "Time"), sep = " ") %>%
  mutate(Type   = case_when(Location == "Wall"  ~ "Wall",
                            Location == "Water" ~ "Water",
                            TRUE                ~ "Nascent microbialites"),
         #columns: nascent = time > location; Wall and Water = type > time
         Panel  = ifelse(Type == "Nascent microbialites", Time, Type),
         Panel  = factor(Panel, levels = c("Oct_2019", "Apr_2021", "Oct_2021", "Apr_2022", "Wall", "Water"),
                         labels = c("Oct 2019", "Apr 2021", "Oct 2021", "Apr 2022", "Wall", "Water")),
         Column = ifelse(Type == "Nascent microbialites", Location, time_short[Time]),
         Column = factor(Column, levels = c("West", "South", "East", time_short)),
         Phylum = factor(Phylum, levels = unique(dat$Phylum)),
         Order  = factor(Order,  levels = rev(unique(dat$Order))),
         Range  = cut(Abundance, breaks = c(0, 1, 5, 10, 25, 50, 100),
                      labels = range_labels, right = FALSE))   # e.g. 1 - 5% means >= 1 and < 5

#Generating plot
p <- ggplot(df, aes(x = Column, y = Order, size = Range, colour = Type)) +
  geom_point() +
  facet_grid(Phylum ~ Panel, scales = "free", space = "free", switch = "both") +
  scale_size_manual(values = c(0.8, 2, 3.5, 5, 7, 9),
                    breaks = range_labels, drop = FALSE,
                    name = "Mean relative\nabundance") +
  scale_colour_manual(values = c("Nascent microbialites" = "#eb6834",
                                 "Wall"  = "#8e3fa8",
                                 "Water" = "#3a9be0")) +
  guides(colour = guide_legend(override.aes = list(size = 4), order = 1),
         size   = guide_legend(order = 2)) +
  labs(x = NULL, y = NULL, colour = NULL) +
  theme_bw() +
  theme(axis.text.x       = element_text(angle = 90, vjust = 0.5, hjust = 1, colour = "black", face = "bold"),
        axis.text.y       = element_text(colour = "black"),
        strip.placement   = "outside",
        strip.text.y.left = element_text(angle = 0, hjust = 0, vjust = 0.5, face = "bold"),   # phylum, left-aligned and centred on its orders
        strip.text.x      = element_text(face = "bold"),
        strip.background  = element_blank(),
        panel.spacing     = unit(0.2, "lines"),
        panel.grid        = element_blank(),
        legend.position   = "right")

#Display plot
p

#Save plot
ggsave("Figure_3.3_orders_bubble.pdf", p, width = 10, height = 11, device = cairo_pdf)


################################################################################
# FIGURE 3.4
################################################################################

#### GENERATING BARPLOT OF ALL OTUs PER SAMPLE (PANEL A)

#Load libraries
library(ggplot2)
library(reshape2)
library(vegan)
library(ggh4x)
library(patchwork)   # install.packages("patchwork") if needed

#Read in data (one row per sample: Sample, Time, Location, OTU1 ... OTU14433)
abund <- read.delim("All_OTUs.txt", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
otus  <- colnames(abund)[-(1:3)]

#convert data frame from a "wide" format to a "long" format
melted_data <- melt(abund, id = c("Sample", "Time", "Location"), variable.name = "OTU")
melted_data <- melted_data[melted_data$value > 0, ]   # zero values add nothing

#Keep samples ordered the way they're ordered in the data
melted_data$Sample <- factor(melted_data$Sample, levels = abund$Sample)

#Stack OTUs in table order (OTU1 at the bottom)
melted_data$OTU <- factor(melted_data$OTU, levels = rev(otus))

#Strips: nascent microbialites = sampling time > location; Wall and Water = sample type > sampling time
time_short <- c(Oct_2019 = "Oct 2019", Apr_2021 = "Apr 2021", Oct_2021 = "Oct 2021", Apr_2022 = "Apr 2022")
time_cols  <- c("Oct 2019" = "#66C2A5", "Apr 2021" = "#FC8D62", "Oct 2021" = "#8DA0CB", "Apr 2022" = "#E78AC3")
add_strips <- function(d) {
  ww <- d$Location %in% c("Wall", "Water")
  d$Group    <- factor(ifelse(ww, d$Location, time_short[d$Time]), levels = c(time_short, "Wall", "Water"))
  d$Subgroup <- factor(ifelse(ww, time_short[d$Time], d$Location), levels = c("West", "South", "East", time_short))
  d
}
melted_data <- add_strips(melted_data)

#Strip colours: sampling-time strips coloured as in panel B
#(with by_layer_x = FALSE the colours are used outer strips first, then inner strips, left to right)
outer_fill <- c(time_cols, "Wall" = "white", "Water" = "white")
inner      <- unique(melted_data[order(melted_data$Group, melted_data$Subgroup), c("Group", "Subgroup")])
inner_fill <- ifelse(inner$Group %in% c("Wall", "Water"), time_cols[as.character(inner$Subgroup)], "white")
strip_cols <- strip_nested(background_x = elem_list_rect(fill = c(outer_fill, inner_fill), colour = "black"),
                           text_x = elem_list_text(face = "bold"), by_layer_x = FALSE)

#Colours of the dominant OTUs (same as Figure 3.6); every other OTU gets its own random colour
fixed_cols <- c(OTU1 = "#ffdd15", OTU2 = "#faaf40", OTU3 = "#f05a28", OTU4 = "#8cc63f", OTU5 = "#f7f1b3",
                OTU6 = "#be1e2d", OTU7 = "#7f3f97", OTU8 = "#dddb94", OTU9 = "#b9f159", OTU11 = "#54ee6c",
                OTU12 = "#1ede8c", OTU13 = "#10e7ba", OTU14 = "#cda48b", OTU15 = "#8de24c", OTU16 = "#c7beda",
                OTU17 = "#26a9e0", OTU18 = "#7bc5cc", OTU26 = "#6993d5", OTU34 = "#59adea")
set.seed(123)
n <- length(otus)
palette <- setNames(hcl(h = runif(n, 0, 360), c = runif(n, 30, 80), l = runif(n, 55, 88)), otus)
palette[names(fixed_cols)] <- fixed_cols

#Generating plot
barplot <- ggplot(melted_data, aes(x = Sample, y = value, fill = OTU)) +
  geom_col(width = 0.9, linewidth = 0) +
  facet_nested(~ Group + Subgroup, scales = "free_x", space = "free_x", strip = strip_cols) +
  theme(panel.background = element_blank(),
        text = element_text(face = "bold"),
        axis.text.x  = element_text(angle = 90, size = 6.2, colour = "black", vjust = 0.5, hjust = 1),
        axis.title.y = element_text(size = 10),
        axis.text.y  = element_text(colour = "black", size = 9),
        panel.spacing.x = unit(0.1, "lines"),
        legend.position = "none") +
  scale_y_continuous(expand = c(0, 0)) +
  scale_fill_manual(values = palette) +
  labs(x = "", y = "Relative abundance (%)")

---------------------------------------------------------------------------------------------------------------------------------------
#### CALCULATE SHANNON INDEX AND KRUSKAL-WALLIS (PANEL B)

#Community matrix: samples as rows
nums_matrix <- as.matrix(abund[, otus])

#Calculate Shannon diversity per sample
scores_df <- data.frame(Sample   = abund$Sample,
                        Location = factor(abund$Location, levels = c("West", "South", "East", "Wall", "Water")),
                        Time     = factor(time_short[abund$Time], levels = time_short),
                        Shannon  = diversity(nums_matrix, index = "shannon"))

#Save the values for the results text
write.csv(scores_df, "Diversity_per_sample.csv", row.names = FALSE)

#Kruskal-Wallis test per location: does Shannon differ between sampling times?
kw_labels <- do.call(rbind, lapply(split(scores_df, scores_df$Location), function(d) {
  d <- droplevels(d)
  p <- kruskal.test(Shannon ~ Time, data = d)$p.value
  data.frame(Location = unique(d$Location),
             label    = paste0("italic(p)~'='~'", signif(p, 2), "'"))   # e.g. p = 5.5e-06
}))
print(kw_labels)

#Kruskal-Wallis for all nascent microbialites pooled (for the Results text)
nascent <- subset(scores_df, Location %in% c("West", "South", "East"))
print(kruskal.test(Shannon ~ Time, data = nascent))
# Expected: chi-squared = 54.96, df = 3, p < 0.001

#Shannon diversity box plots: one panel per location, one box per sampling time
shan_box_plot <- ggplot(scores_df, aes(x = Time, y = Shannon, fill = Time)) +
  geom_boxplot(colour = "black", outlier.shape = NA, width = 0.7) +
  facet_grid(. ~ Location, scales = "free_x", space = "free_x") +
  geom_text(data = kw_labels, aes(x = Inf, y = Inf, label = label), parse = TRUE,
            inherit.aes = FALSE, hjust = 1.1, vjust = 1.5, size = 3.2, fontface = "bold") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +   # room for the p-value
  scale_fill_manual(values = time_cols) +
  labs(x = "", y = "Shannon diversity (H')", fill = "Sampling time") +
  theme_bw() +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        text = element_text(face = "bold"),
        axis.text.x  = element_blank(), axis.ticks.x = element_blank(),
        axis.text.y  = element_text(colour = "black", size = 9),
        strip.background = element_rect(fill = "white"),
        legend.position = "bottom") +
  guides(fill = guide_legend(title.position = "top", title.hjust = 0.5))

---------------------------------------------------------------------------------------------------------------------------------------
#### COMBINE PANEL A ABOVE PANEL B

fig3.4 <- barplot / shan_box_plot +
  plot_layout(heights = c(1.6, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 16, face = "bold"))

fig3.4

#Save plot (9.5 x 7 in = landscape page, insert at 100%)
ggsave("Figure_3.4_OTUs_Shannon.pdf", fig3.4, width = 9.5, height = 7, device = cairo_pdf)

################################################################################
# FIGURE 3.5A (and Table A8)
################################################################################

#### GENERATING 3D NMDS PLOT OF ALL OTUs

#Load libraries
library(vegan)
library(plotly)
library(scatterplot3d)   # install.packages("scatterplot3d") if needed

#Read in data (one row per sample: Sample, Time, Location, OTU1 ... OTU14433)
abund <- read.delim("All_OTUs.txt", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
nums_matrix <- as.matrix(abund[, 4:ncol(abund)])

#Run NMDS (3D)
set.seed(123)
nmds <- metaMDS(nums_matrix, k = 3, distance = "bray", trymax = 100)
cat("NMDS stress:", round(nmds$stress, 3), "\n")   # report this in the caption

#Extract NMDS scores and add metadata
data.scores <- as.data.frame(scores(nmds, "sites"))
data.scores$Sample   <- abund$Sample
data.scores$Time     <- factor(abund$Time, levels = c("Oct_2019", "Apr_2021", "Oct_2021", "Apr_2022"),
                               labels = c("Oct 2019", "Apr 2021", "Oct 2021", "Apr 2022"))
data.scores$Location <- factor(abund$Location, levels = c("West", "South", "East", "Wall", "Water"))

#Colours (as in Figure 3.4B) and symbols
time_cols   <- c("Oct 2019" = "#66C2A5", "Apr 2021" = "#FC8D62", "Oct 2021" = "#8DA0CB", "Apr 2022" = "#E78AC3")
loc_symbols <- c("circle", "diamond", "square", "cross", "x")

#3D plot (interactive; rotate, then save the view with the camera icon)
plot_3D <- plot_ly(data.scores, x = ~NMDS1, y = ~NMDS2, z = ~NMDS3,
                   color = ~Time, colors = time_cols,
                   symbol = ~Location, symbols = loc_symbols,
                   marker = list(size = 5),
                   text = ~paste("<br>Sample:", Sample, "<br>Location:", Location)) %>%
  add_markers()

clean_axis <- function(title) {
  list(title = title, showgrid = FALSE, zeroline = FALSE, showbackground = FALSE,
       showline = TRUE, linecolor = "black", showspikes = FALSE)
}
plot_3D <- plot_3D %>%
  layout(scene = list(xaxis = clean_axis("NMDS1"), yaxis = clean_axis("NMDS2"), zaxis = clean_axis("NMDS3")),
         paper_bgcolor = "white")

#Show plot
plot_3D

#Save a high-resolution image of panel A (needs the kaleido package)
plotly::save_image(plot_3D, "Figure_3.5A_NMDS_3D.png", scale = 4)

---------------------------------------------------------------------------------------------------------------------------------------
#### CALCULATE PAIRWISE ANOSIM (BY SAMPLING TIME AND BY LOCATION; TABLE A8)

#Pairwise ANOSIM for every pair of groups
pairwise_anosim <- function(df, group_col, perms = 9999) {
  groups <- unique(as.character(df[[group_col]]))
  pairs  <- combn(groups, 2, simplify = FALSE)
  do.call(rbind, lapply(pairs, function(p) {
    sub <- df[df[[group_col]] %in% p, ]
    set.seed(123)
    ano <- anosim(as.matrix(sub[, 4:ncol(sub)]), sub[[group_col]],
                  distance = "bray", permutations = perms)
    data.frame(Group1 = p[1], Group2 = p[2], R = round(ano$statistic, 3), p = ano$signif)
  }))
}

anosim_time     <- pairwise_anosim(abund, "Time")
anosim_location <- pairwise_anosim(abund, "Location")
anosim_time
anosim_location

write.csv(anosim_time,     "ANOSIM_pairwise_time.csv",     row.names = FALSE)
write.csv(anosim_location, "ANOSIM_pairwise_location.csv", row.names = FALSE)

---------------------------------------------------------------------------------------------------------------------------------------
#### CALCULATE ANOSIM (ALL MICROBIALITES V WATER; TABLE A8)

#Collapse nascent and wall microbialites into one group
abund$Group <- ifelse(abund$Location %in% c("West", "South", "East", "Wall"), "Microbialite", "Water")

#Run ANOSIM
set.seed(123)
ano <- anosim(nums_matrix, abund$Group, distance = "bray", permutations = 9999)

cat("Microbialites vs Water", "\tR-value:\t", ano$statistic,
    "\tP-value:\t", ano$signif, "\n")

################################################################################
# FIGURE 3.5B
################################################################################

#### GENERATING NMDS PLOT WITH BVSTEP FAMILIES (SAME METHOD AS FIGURE 2.8C)

#Load libraries
library(vegan)
library(ggplot2)
library(ggrepel)   # install.packages("ggrepel") if needed

bv.step <- function(fix.mat, var.mat,
                    fix.dist.method="bray", var.dist.method="euclidean", correlation.method="spearman",
                    scale.fix=FALSE, scale.var=TRUE,
                    max.rho=0.95,
                    min.delta.rho=0.001,
                    random.selection=TRUE,
                    prop.selected.var=0.2,
                    num.restarts=10,
                    var.always.include=NULL,
                    var.exclude=NULL,
                    output.best=10
){

  if(dim(fix.mat)[1] != dim(var.mat)[1]){stop("fixed and variable matrices must have the same number of rows")}
  if(sum(var.always.include %in% var.exclude) > 0){stop("var.always.include and var.exclude share a variable")}
  require(vegan)

  if(scale.fix){fix.mat<-scale(fix.mat)}else{fix.mat<-fix.mat}
  if(scale.var){var.mat<-scale(var.mat)}else{var.mat<-var.mat}

  fix.dist <- vegdist(as.matrix(fix.mat), method=fix.dist.method)

  #an initial removal phase
  var.dist.full <- vegdist(as.matrix(var.mat), method=var.dist.method)
  full.cor <- suppressWarnings(cor.test(fix.dist, var.dist.full, method=correlation.method))$estimate
  var.comb <- combn(1:ncol(var.mat), ncol(var.mat)-1)
  RES <- data.frame(var.excl=rep(NA,ncol(var.comb)), n.var=ncol(var.mat)-1, rho=NA)
  for(i in 1:dim(var.comb)[2]){
    var.dist <- vegdist(as.matrix(var.mat[,var.comb[,i]]), method=var.dist.method)
    temp <- suppressWarnings(cor.test(fix.dist, var.dist, method=correlation.method))
    RES$var.excl[i] <- c(1:ncol(var.mat))[-var.comb[,i]]
    RES$rho[i] <- temp$estimate
  }
  delta.rho <- RES$rho - full.cor
  exclude <- sort(unique(c(RES$var.excl[which(abs(delta.rho) < min.delta.rho)], var.exclude)))

  if(random.selection){
    num.restarts=num.restarts
    prop.selected.var=prop.selected.var
    prob<-rep(1,ncol(var.mat))
    if(prop.selected.var< 1){
      prob[exclude]<-0
    }
    n.selected.var <- min(sum(prob),prop.selected.var*dim(var.mat)[2])
  } else {
    num.restarts=1
    prop.selected.var=1
    prob<-rep(1,ncol(var.mat))
    n.selected.var <- min(sum(prob),prop.selected.var*dim(var.mat)[2])
  }

  RES_TOT <- c()
  for(i in 1:num.restarts){
    step=1
    RES <- data.frame(step=step, step.dir="F", var.incl=NA, n.var=0, rho=0)
    attr(RES$step.dir, "levels") <- c("F","B")
    best.comb <- which.max(RES$rho)
    best.rho <- RES$rho[best.comb]
    delta.rho <- Inf
    selected.var <- sort(unique(c(sample(1:dim(var.mat)[2], n.selected.var, prob=prob), var.always.include)))
    while(best.rho < max.rho & delta.rho > min.delta.rho & RES$n.var[best.comb] < length(selected.var)){
      #forward step
      step.dir="F"
      step=step+1
      var.comb <- combn(selected.var, RES$n.var[best.comb]+1, simplify=FALSE)
      if(RES$n.var[best.comb] == 0){
        var.comb.incl<-1:length(var.comb)
      } else {
        var.keep <- as.numeric(unlist(strsplit(RES$var.incl[best.comb], ",")))
        temp <- NA*1:length(var.comb)
        for(j in 1:length(temp)){
          temp[j] <- all(var.keep %in% var.comb[[j]])
        }
        var.comb.incl <- which(temp==1)
      }

      RES.f <- data.frame(step=rep(step, length(var.comb.incl)), step.dir=step.dir, var.incl=NA, n.var=RES$n.var[best.comb]+1, rho=NA)
      for(f in 1:length(var.comb.incl)){
        var.incl <- var.comb[[var.comb.incl[f]]]
        var.incl <- var.incl[order(var.incl)]
        var.dist <- vegdist(as.matrix(var.mat[,var.incl]), method=var.dist.method)
        temp <- suppressWarnings(cor.test(fix.dist, var.dist, method=correlation.method))
        RES.f$var.incl[f] <- paste(var.incl, collapse=",")
        RES.f$rho[f] <- temp$estimate
      }

      last.F <- max(which(RES$step.dir=="F"))
      RES <- rbind(RES, RES.f[which.max(RES.f$rho),])
      best.comb <- which.max(RES$rho)
      delta.rho <- RES$rho[best.comb] - best.rho
      best.rho <- RES$rho[best.comb]

      if(best.comb == step){
        while(best.comb == step & RES$n.var[best.comb] > 1){
          #backward step
          step.dir="B"
          step <- step+1
          var.keep <- as.numeric(unlist(strsplit(RES$var.incl[best.comb], ",")))
          var.comb <- combn(var.keep, RES$n.var[best.comb]-1, simplify=FALSE)
          RES.b <- data.frame(step=rep(step, length(var.comb)), step.dir=step.dir, var.incl=NA, n.var=RES$n.var[best.comb]-1, rho=NA)
          for(b in 1:length(var.comb)){
            var.incl <- var.comb[[b]]
            var.incl <- var.incl[order(var.incl)]
            var.dist <- vegdist(as.matrix(var.mat[,var.incl]), method=var.dist.method)
            temp <- suppressWarnings(cor.test(fix.dist, var.dist, method=correlation.method))
            RES.b$var.incl[b] <- paste(var.incl, collapse=",")
            RES.b$rho[b] <- temp$estimate
          }
          RES <- rbind(RES, RES.b[which.max(RES.b$rho),])
          best.comb <- which.max(RES$rho)
          best.rho<- RES$rho[best.comb]
        }
      } else {
        break()
      }

    }

    RES_TOT <- rbind(RES_TOT, RES[2:dim(RES)[1],])
    print(paste(round((i/num.restarts)*100,3), "% finished"))
  }

  RES_TOT <- unique(RES_TOT[,3:5])


  if(dim(RES_TOT)[1] > output.best){
    order.by.best <- RES_TOT[order(RES_TOT$rho, decreasing=TRUE)[1:output.best],]
  } else {
    order.by.best <-  RES_TOT[order(RES_TOT$rho, decreasing=TRUE), ]
  }
  rownames(order.by.best)<-NULL

  order.by.i.comb <- c()
  for(i in 1:length(selected.var)){
    f1 <- which(RES_TOT$n.var==i)
    f2 <- which.max(RES_TOT$rho[f1])
    order.by.i.comb <- rbind(order.by.i.comb, RES_TOT[f1[f2],])
  }
  rownames(order.by.i.comb)<-NULL

  if(length(exclude)<1){var.exclude=NULL} else {var.exclude=exclude}
  out <- list(
    order.by.best=order.by.best,
    order.by.i.comb=order.by.i.comb,
    best.model.vars=paste(colnames(var.mat)[as.numeric(unlist(strsplit(order.by.best$var.incl[1], ",")))], collapse=","),
    best.model.rho=order.by.best$rho[1],
    var.always.include=var.always.include,
    var.exclude=var.exclude
  )
  out

}

#Read in data (families as rows -> transpose to have sample names on rows)
abund_table <- read.delim("Family_spe.txt", row.names = 1, header = TRUE, check.names = FALSE)
abund_table <- as.data.frame(t(abund_table))
abund_table <- abund_table[, colSums(abund_table) > 0]   # wisconsin() cannot handle all-zero columns

#Get grouping information
grouping_info <- read.delim("Grouping_info.txt", row.names = 1, header = TRUE,
                            check.names = FALSE, stringsAsFactors = FALSE)
grouping_info <- grouping_info[rownames(abund_table), ]
grouping_info$Time     <- factor(grouping_info$Time, levels = c("Oct_2019", "Apr_2021", "Oct_2021", "Apr_2022"),
                                 labels = c("Oct 2019", "Apr 2021", "Oct 2021", "Apr 2022"))
grouping_info$Location <- factor(grouping_info$Location, levels = c("West", "South", "East", "Wall", "Water"))

#Parameters (same as Chapter 2)
cmethod<-"pearson" #Correlation method to use: pearson, pearman, kendall
fmethod<-"bray" #Fixed distance method
vmethod<-"bray" #Variable distance method
nmethod<-"bray" #NMDS distance method

#Families BVSTEP may choose from: named families only ("Unknown_Family" and "*_unclassified" removed)
named_fams <- colnames(abund_table)[!grepl("Unknown|unclassified", colnames(abund_table), ignore.case = TRUE)]
bv_mat <- abund_table[, named_fams]

set.seed(123)
res.bv.step.biobio <- bv.step(wisconsin(abund_table), wisconsin(bv_mat),
                              fix.dist.method=fmethod, var.dist.method=vmethod,correlation.method=cmethod,
                              scale.fix=FALSE, scale.var=FALSE,
                              max.rho=0.95, min.delta.rho=0.001,
                              random.selection=TRUE,
                              prop.selected.var=0.3,
                              num.restarts=10,
                              output.best=10,
                              var.always.include=NULL)

#Get the 10 best subset of taxa
taxaNames<-colnames(bv_mat)
bestTaxaFit<-""
for(i in (1:length(res.bv.step.biobio$order.by.best$var.incl)))
{
  bestTaxaFit[i]<-paste(paste(taxaNames[as.numeric(unlist(strsplit(res.bv.step.biobio$order.by.best$var.incl[i], split=",")))],collapse=' + '), " = ",res.bv.step.biobio$order.by.best$rho[i],sep="")
}
bestTaxaFit<-data.frame(bestTaxaFit)
colnames(bestTaxaFit)<-"Best combination of taxa with similarity score"

bestTaxaFit

#Generate NMDS plot
set.seed(123)
MDS_res=metaMDS(abund_table, distance = nmethod, k = 2, trymax = 50)
cat("NMDS stress:", round(MDS_res$stress, 3), "\n")   # 0.130 in Figure 3.5B

#Best BVSTEP combination (row 1)
bio.keep <- as.numeric(unlist(strsplit(res.bv.step.biobio$order.by.best$var.incl[1], ",")))

# Check selected taxa
print(taxaNames[bio.keep])

# Fit selected taxa onto NMDS
bio.fit <- envfit(MDS_res, bv_mat[, bio.keep, drop = FALSE], perm = 999)

# View envfit statistics
bio.fit

# Extract site scores and add grouping information
df <- as.data.frame(scores(MDS_res, display = "sites"))
df$Time     <- grouping_info[rownames(df), "Time"]
df$Location <- grouping_info[rownames(df), "Location"]

# Extract and scale vector scores
df_biofit <- scores(bio.fit, display = "vectors")
df_biofit <- as.data.frame(df_biofit * vegan:::ordiArrowMul(df_biofit))
df_biofit$Family <- rownames(df_biofit)

# Plot NMDS with taxa vectors (square panel; shared legend is placed under panel A)
fitted_NMDS <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey80") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey80") +
  geom_point(data = df, aes(NMDS1, NMDS2, colour = Time, shape = Location), size = 2.4, alpha = 0.85) +
  geom_segment(data = df_biofit, aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
               arrow = arrow(length = unit(0.2, "cm")), colour = "grey30") +
  geom_text_repel(data = df_biofit, aes(NMDS1, NMDS2, label = Family),
                  size = 3.5, colour = "grey20", max.overlaps = Inf, segment.colour = NA) +
  scale_colour_manual(values = c("Oct 2019" = "#66C2A5", "Apr 2021" = "#FC8D62",
                                 "Oct 2021" = "#8DA0CB", "Apr 2022" = "#E78AC3"), name = "Time") +
  scale_shape_manual(values = c(West = 16, South = 18, East = 15, Wall = 3, Water = 4), name = "Location") +
  labs(x = "NMDS1", y = "NMDS2") +
  theme_bw() +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank(), axis.line = element_line(colour = "black"),
        axis.text = element_text(colour = "black", face = "bold"),
        axis.title = element_text(face = "bold"))

# Display plot
fitted_NMDS

# Save panel B as a square, without its legend
ggsave("Figure_3.5B_NMDS_BVSTEP.pdf", fitted_NMDS + theme(legend.position = "none"),
       width = 5, height = 5, useDingbats = FALSE)

################################################################################
# FIGURE 3.6 (and Table A9)
################################################################################

#### IDENTIFYING OTUs CONSERVED ACROSS ALL NASCENT MICROBIALITES

#Read in data
abund <- read.delim("All_OTUs.txt", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
otus  <- colnames(abund)[-(1:3)]

#OTUs present (> 0) in every nascent microbialite (West, South, East; all sampling times)
nascent   <- abund[abund$Location %in% c("West", "South", "East"), ]
conserved <- otus[colSums(nascent[, otus] > 0) == nrow(nascent)]
conserved   # OTU1, OTU2, OTU3, OTU6, OTU7, OTU17, OTU61

#How many wall and water samples contain each conserved OTU
sapply(c("Wall", "Water"), function(l) colSums(abund[abund$Location == l, conserved] > 0))

#Table A9: relative abundance of the conserved OTUs in every sample
write.csv(abund[, c("Sample", "Time", "Location", conserved)], "Table_A9_conserved_OTUs.csv", row.names = FALSE)

---------------------------------------------------------------------------------------------------------------------------------------
#### GENERATING BARPLOT FOR CONSERVED OTUs

#Load libraries
library(ggplot2)
library(reshape2)
library(ggh4x)

#convert data frame from a "wide" format to a "long" format
melted_data <- melt(abund[, c("Sample", "Time", "Location", conserved)],
                    id = c("Sample", "Time", "Location"), variable.name = "OTU")

#Keep samples ordered the way they're ordered in the data
melted_data$Sample <- factor(melted_data$Sample, levels = abund$Sample)

#Strips: nascent microbialites = sampling time > location; Wall and Water = sample type > sampling time
time_long  <- c(Oct_2019 = "October 2019", Apr_2021 = "April 2021", Oct_2021 = "Oct 2021", Apr_2022 = "April 2022")
time_short <- c(Oct_2019 = "Oct 2019", Apr_2021 = "Apr 2021", Oct_2021 = "Oct 2021", Apr_2022 = "Apr 2022")
ww <- melted_data$Location %in% c("Wall", "Water")
melted_data$Group    <- factor(ifelse(ww, melted_data$Location, time_long[melted_data$Time]), levels = c(time_long, "Wall", "Water"))
melted_data$Subgroup <- factor(ifelse(ww, time_short[melted_data$Time], melted_data$Location), levels = c("West", "South", "East", time_short))

#OTU colours (as in the final Figure 3.6) and legend labels
otu_cols <- c(OTU1 = "#ffdd15", OTU2 = "#fbb03f", OTU3 = "#f15a29", OTU6 = "#be1e2d",
              OTU7 = "#7f3f98", OTU17 = "#25aae1", OTU61 = "#9b8578")
otu_labs <- c(OTU1 = "OTU1: Microcoleus sp.", OTU2 = "OTU2: Rivularia sp.", OTU3 = "OTU3: Leptolyngbya sp.",
              OTU6 = "OTU6: Calothrix sp.", OTU7 = "OTU7: Xenococcaceae cyanobacterium CENA348",
              OTU17 = "OTU17: Silanimonas sp.", OTU61 = "OTU61: Hydrogenophaga sp. SWA CA P2.10")
melted_data$OTU <- factor(melted_data$OTU, levels = rev(conserved))   # OTU1 at the bottom

#Strip colours: sampling-time strips coloured as in Figure 3.4
time_cols  <- c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3")
outer_fill <- c(time_cols, "white", "white")
inner      <- unique(melted_data[order(melted_data$Group, melted_data$Subgroup), c("Group", "Subgroup")])
inner_fill <- ifelse(inner$Group %in% c("Wall", "Water"),
                     setNames(time_cols, time_short)[as.character(inner$Subgroup)], "white")

#Generating plot
barplot <- ggplot(melted_data, aes(x = Sample, y = value, fill = OTU)) +
  geom_bar(stat = "identity", width = 0.85) +
  facet_nested(~ Group + Subgroup, scales = "free_x", space = "free_x",
               strip = strip_nested(background_x = elem_list_rect(fill = c(outer_fill, inner_fill), colour = "black"),
                                    text_x = elem_list_text(face = "bold"), by_layer_x = FALSE)) +
  theme(panel.background = element_blank(),
        text = element_text(face = "bold"),
        axis.text.x = element_text(angle = 90, size = 6.2, colour = "black", vjust = 0.5, hjust = 1),
        axis.title.y = element_text(size = 11),
        axis.text.y = element_text(colour = "black", size = 10),
        panel.spacing.x = unit(0, "lines"),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.4),
        legend.position = "bottom",
        legend.title = element_blank(),
        legend.text = element_text(size = 9, face = "plain")) +
  scale_y_continuous(expand = c(0,0), limits = c(0, 80)) +
  scale_fill_manual(values = otu_cols, labels = otu_labs, breaks = conserved) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(x = "", y = "Relative abundance (%)")

barplot

#Save plot (9.7 x 5.25 in = landscape page)
ggsave("Figure_3.6_conserved_OTUs.pdf", barplot, width = 9.7, height = 5.25)

