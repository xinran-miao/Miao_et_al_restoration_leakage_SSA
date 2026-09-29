# ==============================================================================
# Dynamic difference-in-differences analysis of restoration leakage
# ==============================================================================
#
# This streamlined script estimates event-time effects of three restoration
# interventions on cumulative forest loss within the restoration polygon and
# in surrounding 5-km and 10-km landscapes. 

library(did)
library(tidyverse)

# ==============================================================================
# 1. Data preparation
# ==============================================================================
matched_data <- read.csv(
  "Code_2/Method_for_1st_chapter/matching_update/each_belt/PSM/matched_data_combined_psm_0.2_with_belt_withpercntg.csv"
)

df_long <- matched_data %>%
  filter(percntg > 0.2)

df_long <- df_long %>%
  select(-"percntg")

# Remove the "X" prefix from column names.
colnames(df_long) <- gsub("^X", "", colnames(df_long))

# Remove the column named "0".
df_long <- df_long %>%
  select(-"0")

# Define identifier columns that are not year variables.
id_vars <- c(
  "ID",
  "Plot_ID",
  "Country",
  "Rst_Typ",
  "year_mn",
  "trecvr2",
  "WDPAflg",
  "Frs2000",
  "plyg_ID",
  "ClstrID",
  "Treatment",
  "elevatn",
  "ppltn_d",
  "slope",
  "dstnc__",
  "trvl_tm",
  "agrstbl",
  "biome",
  "distance",
  "subclass",
  "Belt_Label",
  "Rst_Typ_matched",
  "matchID"
)

# Reshape annual forest-loss columns from wide to long format.
combined_data_long <- df_long %>%
  pivot_longer(
    cols = -all_of(id_vars),
    names_to = "loss.year",
    values_to = "forest.loss"
  )

# Convert variable types.
combined_data_long <- combined_data_long %>%
  mutate(
    loss.year = as.integer(loss.year),
    Frs2000 = as.integer(Frs2000),
    forest.loss = as.integer(forest.loss)
  )

# Calculate cumulative forest loss.
combined_data_long <- combined_data_long %>%
  group_by(ID, Belt_Label) %>%
  arrange(loss.year, .by_group = TRUE) %>%
  mutate(
    cumulative.forest.loss = cumsum(forest.loss),
    cumulative.forest.loss.prop = cumulative.forest.loss / Frs2000
  )

# Remove observations with no forest cover in 2000.
combined_data_0 <- combined_data_long %>%
  filter(Frs2000 != 0)

# Prepare the dataset for the DiD analysis.
combined_data_v1 <- combined_data_0 %>%
  mutate(
    year_mn = as.numeric(year_mn),
    year = loss.year,
    first.loss.year = year_mn,
    treatment = year >= first.loss.year,
    treatment = ifelse(is.na(treatment), FALSE, treatment),
    treatment.n = ifelse(treatment, 1, 0),
    cumulative.forest.loss.perc = cumulative.forest.loss.prop * 100
  ) %>%
  mutate(
    first.loss.year = ifelse(is.na(first.loss.year), 0, first.loss.year)
  )

did_panel <- combined_data_v1

# ==============================================================================
# 2. Natural Regeneration & Assisted Natural Regeneration
# ==============================================================================

# Never-treated comparison group: within restoration polygons.

did_subset_never <- did_panel %>%
  filter(
    Belt_Label %in% c("RestoredPoly"),
    Rst_Typ_matched == "Assisted Natural Regeneration")

dynamic_did <- att_gt(
  data = did_subset_never,
  yname = "cumulative.forest.loss.perc",
  tname = "year",
  idname = "Plot_ID",
  gname = "first.loss.year",
  control_group = "nevertreated",
  base_period = "varying",
  xformla = NULL,
  clustervars = "Plot_ID",
  bstrap = T,
  cband = T
)

dynamic_did <- aggte(
  dynamic_did,
  type = "dynamic",
  na.rm = T
)

csa.did.within.never <- data.frame(
  year.since = dynamic_did$egt,
  estimate = dynamic_did$att.egt,
  lci = dynamic_did$att.egt - dynamic_did$crit.val.egt * dynamic_did$se.egt,
  uci = dynamic_did$att.egt + dynamic_did$crit.val.egt * dynamic_did$se.egt,
  p.value = NA,
  method = "Callaway & Sant'Anna 2021",
  buffer.size = "within",
  Rst_tye = "Assisted Natural Regeneration"
)

# 5-km buffer.

did_subset_never <- did_panel %>%
  filter(
    Belt_Label %in% c("1km", "2.5km", "5km"),
    Rst_Typ_matched == "Assisted Natural Regeneration")

dynamic_did <- att_gt(
  data = did_subset_never,
  yname = "cumulative.forest.loss.perc",
  tname = "year",
  idname = "Plot_ID",
  gname = "first.loss.year",
  control_group = "nevertreated",
  base_period = "varying",
  xformla = NULL,
  clustervars = "Plot_ID",
  bstrap = T,
  cband = T
)

dynamic_did <- aggte(
  dynamic_did,
  type = "dynamic",
  na.rm = T
)

csa.did.5km.never <- data.frame(
  year.since = dynamic_did$egt,
  estimate = dynamic_did$att.egt,
  lci = dynamic_did$att.egt - dynamic_did$crit.val.egt * dynamic_did$se.egt,
  uci = dynamic_did$att.egt + dynamic_did$crit.val.egt * dynamic_did$se.egt,
  p.value = NA,
  method = "Callaway & Sant'Anna 2021",
  buffer.size = "5km",
  Rst_tye = "Assisted Natural Regeneration"
)

# 10-km buffer.

did_subset_never <- did_panel %>%
  filter(
    Belt_Label %in% c("1km", "2.5km", "5km","10km"),
    Rst_Typ_matched == "Assisted Natural Regeneration")

dynamic_did <- att_gt(
  data = did_subset_never,
  yname = "cumulative.forest.loss.perc",
  tname = "year",
  idname = "Plot_ID",
  gname = "first.loss.year",
  control_group = "nevertreated",
  base_period = "varying",
  xformla = NULL,
  clustervars = "Plot_ID",
  bstrap = T,
  cband = T
)

dynamic_did <- aggte(
  dynamic_did,
  type = "dynamic",
  na.rm = T
)

csa.did.10km.never <- data.frame(
  year.since = dynamic_did$egt,
  estimate = dynamic_did$att.egt,
  lci = dynamic_did$att.egt - dynamic_did$crit.val.egt * dynamic_did$se.egt,
  uci = dynamic_did$att.egt + dynamic_did$crit.val.egt * dynamic_did$se.egt,
  p.value = NA,
  method = "Callaway & Sant'Anna 2021",
  buffer.size = "10km",
  Rst_tye = "Assisted Natural Regeneration"
)

csa.did.within.never
csa.did.5km.never
csa.did.10km.never

did.sum.ANR.never <- rbind(
  csa.did.within.never,
  csa.did.5km.never,
  csa.did.10km.never
)

# Not-yet-treated comparison group.

did_subset_not_yet <- did_panel %>%
  filter(
    Belt_Label %in% c("RestoredPoly"),
    Rst_Typ_matched == "Assisted Natural Regeneration",
    first.loss.year != 0
  )

dynamic_did <- att_gt(
  data = did_subset_not_yet,
  yname = "cumulative.forest.loss.perc",
  tname = "year",
  idname = "Plot_ID",
  gname = "first.loss.year",
  control_group = "notyettreated",
  base_period = "varying",
  xformla = NULL,
  clustervars = "Plot_ID",
  bstrap = T,
  cband = T
)

dynamic_did <- aggte(
  dynamic_did,
  type = "dynamic",
  na.rm = T
)

csa.did.within.yet <- data.frame(
  year.since = dynamic_did$egt,
  estimate = dynamic_did$att.egt,
  lci = dynamic_did$att.egt - dynamic_did$crit.val.egt * dynamic_did$se.egt,
  uci = dynamic_did$att.egt + dynamic_did$crit.val.egt * dynamic_did$se.egt,
  p.value = NA,
  method = "Callaway yettotreated",
  buffer.size = "within",
  Rst_tye = "Assisted Natural Regeneration"
)

# 5-km buffer.

did_subset_not_yet <- did_panel %>%
  filter(
    Belt_Label %in% c("1km", "2.5km", "5km"),
    Rst_Typ_matched == "Assisted Natural Regeneration",
    first.loss.year != 0
  )

dynamic_did <- att_gt(
  data = did_subset_not_yet,
  yname = "cumulative.forest.loss.perc",
  tname = "year",
  idname = "Plot_ID",
  gname = "first.loss.year",
  control_group = "notyettreated",
  base_period = "varying",
  xformla = NULL,
  clustervars = "Plot_ID",
  bstrap = T,
  cband = T
)

dynamic_did <- aggte(
  dynamic_did,
  type = "dynamic",
  na.rm = T
)

csa.did.5km.yet <- data.frame(
  year.since = dynamic_did$egt,
  estimate = dynamic_did$att.egt,
  lci = dynamic_did$att.egt - dynamic_did$crit.val.egt * dynamic_did$se.egt,
  uci = dynamic_did$att.egt + dynamic_did$crit.val.egt * dynamic_did$se.egt,
  p.value = NA,
  method = "Callaway yettotreated",
  buffer.size = "5km",
  Rst_tye = "Assisted Natural Regeneration"
)

# 10-km buffer.

did_subset_not_yet <- did_panel %>%
  filter(
    Belt_Label %in% c("1km", "2.5km", "5km","10km"),
    Rst_Typ_matched == "Assisted Natural Regeneration",
    first.loss.year != 0
  )

dynamic_did <- att_gt(
  data = did_subset_not_yet,
  yname = "cumulative.forest.loss.perc",
  tname = "year",
  idname = "Plot_ID",
  gname = "first.loss.year",
  control_group = "notyettreated",
  base_period = "varying",
  xformla = NULL,
  clustervars = "Plot_ID",
  bstrap = T,
  cband = T
)

dynamic_did <- aggte(
  dynamic_did,
  type = "dynamic",
  na.rm = T
)

csa.did.10km.yet <- data.frame(
  year.since = dynamic_did$egt,
  estimate = dynamic_did$att.egt,
  lci = dynamic_did$att.egt - dynamic_did$crit.val.egt * dynamic_did$se.egt,
  uci = dynamic_did$att.egt + dynamic_did$crit.val.egt * dynamic_did$se.egt,
  p.value = NA,
  method = "Callaway yettotreated",
  buffer.size = "10km",
  Rst_tye = "Assisted Natural Regeneration"
)

did.sum.ANR.yet <- rbind(
  csa.did.within.yet,
  csa.did.5km.yet,
  csa.did.10km.yet
)

did.sum.ANR.both <- rbind(
  did.sum.ANR.yet,
  did.sum.ANR.never
)

# ==============================================================================
# 3. Active Restoration
# ==============================================================================

# Never-treated comparison group.

did_subset_never <- did_panel %>%
  filter(
    Belt_Label %in% c("RestoredPoly"),
    Rst_Typ_matched == "Active Restoration")

dynamic_did <- att_gt(
  data = did_subset_never,
  yname = "cumulative.forest.loss.perc",
  tname = "year",
  idname = "Plot_ID",
  gname = "first.loss.year",
  control_group = "nevertreated",
  base_period = "varying",
  xformla = NULL,
  clustervars = "Plot_ID",
  bstrap = T,
  cband = T
)

dynamic_did <- aggte(
  dynamic_did,
  type = "dynamic",
  na.rm = T
)

csa.did.within.never <- data.frame(
  year.since = dynamic_did$egt,
  estimate = dynamic_did$att.egt,
  lci = dynamic_did$att.egt - dynamic_did$crit.val.egt * dynamic_did$se.egt,
  uci = dynamic_did$att.egt + dynamic_did$crit.val.egt * dynamic_did$se.egt,
  p.value = NA,
  method = "Callaway & Sant'Anna 2021",
  buffer.size = "within",
  Rst_tye = "Active Restoration"
)

# 5-km buffer.

did_subset_never <- did_panel %>%
  filter(
    Belt_Label %in% c("1km", "2.5km", "5km"),
    Rst_Typ_matched == "Active Restoration")

dynamic_did <- att_gt(
  data = did_subset_never,
  yname = "cumulative.forest.loss.perc",
  tname = "year",
  idname = "Plot_ID",
  gname = "first.loss.year",
  control_group = "nevertreated",
  base_period = "varying",
  xformla = NULL,
  clustervars = "Plot_ID",
  bstrap = T,
  cband = T
)

dynamic_did <- aggte(
  dynamic_did,
  type = "dynamic",
  na.rm = T
)

csa.did.5km.never <- data.frame(
  year.since = dynamic_did$egt,
  estimate = dynamic_did$att.egt,
  lci = dynamic_did$att.egt - dynamic_did$crit.val.egt * dynamic_did$se.egt,
  uci = dynamic_did$att.egt + dynamic_did$crit.val.egt * dynamic_did$se.egt,
  p.value = NA,
  method = "Callaway & Sant'Anna 2021",
  buffer.size = "5km",
  Rst_tye = "Active Restoration"
)

# 10-km buffer.

did_subset_never <- did_panel %>%
  filter(
    Belt_Label %in% c("1km", "2.5km", "5km","10km"),
    Rst_Typ_matched == "Active Restoration")

dynamic_did <- att_gt(
  data = did_subset_never,
  yname = "cumulative.forest.loss.perc",
  tname = "year",
  idname = "Plot_ID",
  gname = "first.loss.year",
  control_group = "nevertreated",
  base_period = "varying",
  xformla = NULL,
  clustervars = "Plot_ID",
  bstrap = T,
  cband = T
)

dynamic_did <- aggte(
  dynamic_did,
  type = "dynamic",
  na.rm = T
)

csa.did.10km.never <- data.frame(
  year.since = dynamic_did$egt,
  estimate = dynamic_did$att.egt,
  lci = dynamic_did$att.egt - dynamic_did$crit.val.egt * dynamic_did$se.egt,
  uci = dynamic_did$att.egt + dynamic_did$crit.val.egt * dynamic_did$se.egt,
  p.value = NA,
  method = "Callaway & Sant'Anna 2021",
  buffer.size = "10km",
  Rst_tye = "Active Restoration"
)

did.sum.active.never <- rbind(
  csa.did.within.never,
  csa.did.5km.never,
  csa.did.10km.never
)

# Not-yet-treated comparison group.

did_subset_not_yet <- did_panel %>%
  filter(
    Belt_Label %in% c("RestoredPoly"),
    Rst_Typ_matched == "Active Restoration",
    first.loss.year != 0
  )

dynamic_did <- att_gt(
  data = did_subset_not_yet,
  yname = "cumulative.forest.loss.perc",
  tname = "year",
  idname = "Plot_ID",
  gname = "first.loss.year",
  control_group = "notyettreated",
  base_period = "varying",
  xformla = NULL,
  clustervars = "Plot_ID",
  bstrap = T,
  cband = T
)

dynamic_did <- aggte(
  dynamic_did,
  type = "dynamic",
  na.rm = T
)

csa.did.within.yet <- data.frame(
  year.since = dynamic_did$egt,
  estimate = dynamic_did$att.egt,
  lci = dynamic_did$att.egt - dynamic_did$crit.val.egt * dynamic_did$se.egt,
  uci = dynamic_did$att.egt + dynamic_did$crit.val.egt * dynamic_did$se.egt,
  p.value = NA,
  method = "Callaway yettotreated",
  buffer.size = "within",
  Rst_tye = "Active Restoration"
)

# 5-km buffer.

did_subset_not_yet <- did_panel %>%
  filter(
    Belt_Label %in% c("1km", "2.5km", "5km"),
    Rst_Typ_matched == "Active Restoration",
    first.loss.year != 0
  )

dynamic_did <- att_gt(
  data = did_subset_not_yet,
  yname = "cumulative.forest.loss.perc",
  tname = "year",
  idname = "Plot_ID",
  gname = "first.loss.year",
  control_group = "notyettreated",
  base_period = "varying",
  xformla = NULL,
  clustervars = "Plot_ID",
  bstrap = T,
  cband = T
)

dynamic_did <- aggte(
  dynamic_did,
  type = "dynamic",
  na.rm = T
)

csa.did.5km.yet <- data.frame(
  year.since = dynamic_did$egt,
  estimate = dynamic_did$att.egt,
  lci = dynamic_did$att.egt - dynamic_did$crit.val.egt * dynamic_did$se.egt,
  uci = dynamic_did$att.egt + dynamic_did$crit.val.egt * dynamic_did$se.egt,
  p.value = NA,
  method = "Callaway yettotreated",
  buffer.size = "5km",
  Rst_tye = "Active Restoration"
)

# 10-km buffer.

did_subset_not_yet <- did_panel %>%
  filter(
    Belt_Label %in% c("1km", "2.5km", "5km","10km"),
    Rst_Typ_matched == "Active Restoration",
    first.loss.year != 0
  )

dynamic_did <- att_gt(
  data = did_subset_not_yet,
  yname = "cumulative.forest.loss.perc",
  tname = "year",
  idname = "Plot_ID",
  gname = "first.loss.year",
  control_group = "notyettreated",
  base_period = "varying",
  xformla = NULL,
  clustervars = "Plot_ID",
  bstrap = T,
  cband = T
)

dynamic_did <- aggte(
  dynamic_did,
  type = "dynamic",
  na.rm = T
)

csa.did.10km.yet <- data.frame(
  year.since = dynamic_did$egt,
  estimate = dynamic_did$att.egt,
  lci = dynamic_did$att.egt - dynamic_did$crit.val.egt * dynamic_did$se.egt,
  uci = dynamic_did$att.egt + dynamic_did$crit.val.egt * dynamic_did$se.egt,
  p.value = NA,
  method = "Callaway yettotreated",
  buffer.size = "10km",
  Rst_tye = "Active Restoration"
)

did.sum.active.yet <- rbind(
  csa.did.within.yet,
  csa.did.5km.yet,
  csa.did.10km.yet
)

did.sum.active.both <- rbind(
  did.sum.active.yet,
  did.sum.active.never
)

# ==============================================================================
# 4. Agroforestry
# ==============================================================================

# Never-treated comparison group.

did_subset_never <- did_panel %>%
  filter(
    Belt_Label %in% c("RestoredPoly"),
    Rst_Typ_matched == "Agroforestry")

dynamic_did <- att_gt(
  data = did_subset_never,
  yname = "cumulative.forest.loss.perc",
  tname = "year",
  idname = "Plot_ID",
  gname = "first.loss.year",
  control_group = "nevertreated",
  base_period = "varying",
  xformla = NULL,
  clustervars = "Plot_ID",
  bstrap = T,
  cband = T
)

dynamic_did <- aggte(
  dynamic_did,
  type = "dynamic",
  na.rm = T
)

csa.did.within.never <- data.frame(
  year.since = dynamic_did$egt,
  estimate = dynamic_did$att.egt,
  lci = dynamic_did$att.egt - dynamic_did$crit.val.egt * dynamic_did$se.egt,
  uci = dynamic_did$att.egt + dynamic_did$crit.val.egt * dynamic_did$se.egt,
  p.value = NA,
  method = "Callaway & Sant'Anna 2021",
  buffer.size = "within",
  Rst_tye = "Agroforestry"
)

# 5-km buffer.

did_subset_never <- did_panel %>%
  filter(
    Belt_Label %in% c("1km", "2.5km", "5km"),
    Rst_Typ_matched == "Agroforestry")

dynamic_did <- att_gt(
  data = did_subset_never,
  yname = "cumulative.forest.loss.perc",
  tname = "year",
  idname = "Plot_ID",
  gname = "first.loss.year",
  control_group = "nevertreated",
  base_period = "varying",
  xformla = NULL,
  clustervars = "Plot_ID",
  bstrap = T,
  cband = T
)

dynamic_did <- aggte(
  dynamic_did,
  type = "dynamic",
  na.rm = T
)

csa.did.5km.never <- data.frame(
  year.since = dynamic_did$egt,
  estimate = dynamic_did$att.egt,
  lci = dynamic_did$att.egt - dynamic_did$crit.val.egt * dynamic_did$se.egt,
  uci = dynamic_did$att.egt + dynamic_did$crit.val.egt * dynamic_did$se.egt,
  p.value = NA,
  method = "Callaway & Sant'Anna 2021",
  buffer.size = "5km",
  Rst_tye = "Agroforestry"
)

# 10-km buffer.

did_subset_never <- did_panel %>%
  filter(
    Belt_Label %in% c("1km", "2.5km", "5km","10km"),
    Rst_Typ_matched == "Agroforestry")

dynamic_did <- att_gt(
  data = did_subset_never,
  yname = "cumulative.forest.loss.perc",
  tname = "year",
  idname = "Plot_ID",
  gname = "first.loss.year",
  control_group = "nevertreated",
  base_period = "varying",
  xformla = NULL,
  clustervars = "Plot_ID",
  bstrap = T,
  cband = T
)

dynamic_did <- aggte(
  dynamic_did,
  type = "dynamic",
  na.rm = T
)

csa.did.10km.never <- data.frame(
  year.since = dynamic_did$egt,
  estimate = dynamic_did$att.egt,
  lci = dynamic_did$att.egt - dynamic_did$crit.val.egt * dynamic_did$se.egt,
  uci = dynamic_did$att.egt + dynamic_did$crit.val.egt * dynamic_did$se.egt,
  p.value = NA,
  method = "Callaway & Sant'Anna 2021",
  buffer.size = "10km",
  Rst_tye = "Agroforestry"
)

did.sum.agro.never <- rbind(
  csa.did.within.never,
  csa.did.5km.never,
  csa.did.10km.never
)

# Not-yet-treated comparison group.

did_subset_not_yet <- did_panel %>%
  filter(
    Belt_Label %in% c("RestoredPoly"),
    Rst_Typ_matched == "Agroforestry",
    first.loss.year != 0
  )

dynamic_did <- att_gt(
  data = did_subset_not_yet,
  yname = "cumulative.forest.loss.perc",
  tname = "year",
  idname = "Plot_ID",
  gname = "first.loss.year",
  control_group = "notyettreated",
  base_period = "varying",
  xformla = NULL,
  clustervars = "Plot_ID",
  bstrap = T,
  cband = T
)

dynamic_did <- aggte(
  dynamic_did,
  type = "dynamic",
  na.rm = T
)

csa.did.within.yet <- data.frame(
  year.since = dynamic_did$egt,
  estimate = dynamic_did$att.egt,
  lci = dynamic_did$att.egt - dynamic_did$crit.val.egt * dynamic_did$se.egt,
  uci = dynamic_did$att.egt + dynamic_did$crit.val.egt * dynamic_did$se.egt,
  p.value = NA,
  method = "Callaway yettotreated",
  buffer.size = "within",
  Rst_tye = "Agroforestry"
)

# 5-km buffer.

did_subset_not_yet <- did_panel %>%
  filter(
    Belt_Label %in% c("1km", "2.5km", "5km"),
    Rst_Typ_matched == "Agroforestry",
    first.loss.year != 0
  )

dynamic_did <- att_gt(
  data = did_subset_not_yet,
  yname = "cumulative.forest.loss.perc",
  tname = "year",
  idname = "Plot_ID",
  gname = "first.loss.year",
  control_group = "notyettreated",
  base_period = "varying",
  xformla = NULL,
  clustervars = "Plot_ID",
  bstrap = T,
  cband = T
)

dynamic_did <- aggte(
  dynamic_did,
  type = "dynamic",
  na.rm = T
)

csa.did.5km.yet <- data.frame(
  year.since = dynamic_did$egt,
  estimate = dynamic_did$att.egt,
  lci = dynamic_did$att.egt - dynamic_did$crit.val.egt * dynamic_did$se.egt,
  uci = dynamic_did$att.egt + dynamic_did$crit.val.egt * dynamic_did$se.egt,
  p.value = NA,
  method = "Callaway yettotreated",
  buffer.size = "5km",
  Rst_tye = "Agroforestry"
)

# 10-km buffer.

did_subset_not_yet <- did_panel %>%
  filter(
    Belt_Label %in% c("1km", "2.5km", "5km","10km"),
    Rst_Typ_matched == "Agroforestry",
    first.loss.year != 0
  )

dynamic_did <- att_gt(
  data = did_subset_not_yet,
  yname = "cumulative.forest.loss.perc",
  tname = "year",
  idname = "Plot_ID",
  gname = "first.loss.year",
  control_group = "notyettreated",
  base_period = "varying",
  xformla = NULL,
  clustervars = "Plot_ID",
  bstrap = T,
  cband = T
)

dynamic_did <- aggte(
  dynamic_did,
  type = "dynamic",
  na.rm = T
)

csa.did.10km.yet <- data.frame(
  year.since = dynamic_did$egt,
  estimate = dynamic_did$att.egt,
  lci = dynamic_did$att.egt - dynamic_did$crit.val.egt * dynamic_did$se.egt,
  uci = dynamic_did$att.egt + dynamic_did$crit.val.egt * dynamic_did$se.egt,
  p.value = NA,
  method = "Callaway yettotreated",
  buffer.size = "10km",
  Rst_tye = "Agroforestry"
)

did.sum.agro.yet <- rbind(
  csa.did.within.yet,
  csa.did.5km.yet,
  csa.did.10km.yet
)

did.sum.agro.both <- rbind(
  did.sum.agro.yet,
  did.sum.agro.never
)

did.sum.alltypes <- rbind(
  did.sum.ANR.both,
  did.sum.active.both,
  did.sum.agro.both
)

write.csv(did_results,"Code_2/Method_for_1st_chapter/Fig2_results/did.sum.both.method_Fig2_v2.csv")

