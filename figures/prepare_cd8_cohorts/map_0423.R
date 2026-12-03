library(Polychrome)
#library(miloR)
library(dittoSeq)
library(dplyr)
library(Seurat)
library(patchwork)
library(ggplot2)
library(SingleR)
library(celldex)
library(RColorBrewer)
library(SingleCellExperiment)
# Load library for pseudobulk DESeq2 scrnaseq analysis
library(tidyverse)
library(cowplot)
# library(Matrix.utils)
library(edgeR)
library(magrittr)
library(Matrix)
library(purrr)
library(reshape2)
library(S4Vectors)
library(tibble)
library(pheatmap) 
library(apeglm)
library(png)
library(DESeq2)
library(data.table)
library(ggrepel)
library(monocle3)
library(miloR)
library(SingleCellExperiment)
library(scater)
library(dplyr)
library(patchwork)


#### prepare 17169,vig,sade_feldman,Huuh

### prepare 17169
CD8 <- readRDS("/ix1/hzarour/Xueke/17-169_CD45P/seurat/17169_20049_all/test/CD8_CPG/3_CD8_labels.rds")
table(CD8$treatment)

CD8@meta.data <- CD8@meta.data %>%
  mutate(
    treatment_all_new = case_when(
      treatment == "PD-1+CPG"     ~ "PD1+CPG",
      TRUE ~ NA_character_
    )
  )

## CD8
table(CD8$sample_ID)
table(CD8$treatment_all_new)
table(CD8$Response,CD8$Time)

library(dplyr)

CD8@meta.data %>%
  distinct(sample_ID, Response, Time,treatment_all_new) %>%   
  dplyr::count(Response, Time,treatment_all_new)   

obj_17169 <- CD8


### prepare vig
### vig
vig <- readRDS("/ix1/hzarour/Xueke/17-169_CD45P/seurat/17169_20049_all/test/CD8_AI_plots/validation/vignally/GSE225063_18071_cd8_analysis_object_231127.rds")

treat_keep <- c("Nivo", "Rela", "Rela+nivo")
time_keep  <- c("Baseline", "Week4")


## -------------------------
## 1) Subset once (shared for all gene sets)
## -------------------------
vig_TIL <- subset(vig, subset = sample_type == "TIL")
vig_use <- subset(vig_TIL, subset = treatment %in% treat_keep & timepoint %in% time_keep)

patient_map <- c(
  "Patient_1"="UOP-002",
  "Patient_2"="UOP-003",
  "Patient_3"="UOP-004",
  "Patient_4"="UOP-005",
  "Patient_5"="UOP-006",
  "Patient_6"="UOP-007",
  "Patient_7"="UOP-008",
  "Patient_8"="UOP-009",
  "Patient_11"="UOP-012",
  "Patient_13"="UOP-014",
  "Patient_14"="UOP-015",
  "Patient_16"="UOP-017",
  "Patient_17"="UOP-018",
  "Patient_18"="UOP-020",
  "Patient_19"="UOP-021",
  "Patient_20"="UOP-022",
  "Patient_21"="UOP-023",
  "Patient_22"="UOP-024",
  "Patient_24"="UOP-026",
  "Patient_25"="UOP-028",
  "Patient_26"="UOP-029",
  "Patient_27"="UOP-030",
  "Patient_28"="UOP-031",
  "Patient_30"="UOP-034",
  "Patient_31"="UOP-035",
  "Patient_32"="UOP-036",
  "Patient_33"="UOP-037",
  "Patient_34"="UOP-038",
  "Patient_35"="UOP-039",
  "Patient_36"="UOP-040",
  "Patient_37"="UOP-041",
  "Patient_38"="UOP-042",
  "Patient_39"="UOP-043",
  "Patient_40"="UOP-044",
  "Patient_41"="UOP-046"
)

vig_use$patient <- unname(patient_map[as.character(vig_use$patient_id)])
response_df <- data.frame(
  patient=c(
    "UOP-001","UOP-002","UOP-003","UOP-007","UOP-009","UOP-017","UOP-018","UOP-022",
    "UOP-024","UOP-030","UOP-034","UOP-038","UOP-039","UOP-041","UOP-046",
    "UOP-004","UOP-005","UOP-008","UOP-013","UOP-020","UOP-021","UOP-023","UOP-028",
    "UOP-031","UOP-035","UOP-036","UOP-040","UOP-048","UOP-049","UOP-050",
    "UOP-006","UOP-011","UOP-012","UOP-014","UOP-015","UOP-025","UOP-026","UOP-029",
    "UOP-033","UOP-037","UOP-042","UOP-043","UOP-044"
  ),
  resp_code=c(
    NA,3,3,1,1,3,1,1,3,0,3,3,0,1,2,
    0,1,1,3,0,3,NA,NA,3,3,2,3,NA,NA,NA,
    2,0,1,0,1,1,1,0,NA,NA,1,2,1
  )
)

response_df$Response <- ifelse(response_df$resp_code == 0, "NR",
                               ifelse(response_df$resp_code %in% c(2,3), "R", NA))

response_map <- setNames(response_df$Response, response_df$patient)

vig_use$Response <- unname(response_map[vig_use$patient])
table(vig_use$Response, useNA="ifany")
vig_use$Time <- ifelse(vig_use$timepoint == "Baseline","pre","post")

vig_use$group <- paste(vig_use$Time, vig_use$Response, sep="_")

vig_use <- subset(vig_use, subset = Response %in% c("NR","R"))

vig_use@meta.data <- vig_use@meta.data %>%
  mutate(
    treatment_all_new = case_when(
      treatment == "Nivo"     ~ "PD1",
      treatment == "Rela" ~ "LAG3",
      treatment == "Rela+nivo"       ~ "PD1+LAG3",
      TRUE ~ NA_character_
    )
  )

table(vig_use$patient)
table(vig_use$Time)
table(vig_use$Response)
table(vig_use$treatment_all_new)
obj_vig <- vig_use


### prepare sade_Feldman
sade <- readRDS("/ix1/hzarour/Xueke/17-169_CD45P/seurat/17169_20049_all/test/CD8_AI_plots/validation/feldman/seurat_allcells/Feldman_CD8_seurat_final.rds")

table(sade$therapy)
table(sade$response)
table(sade$Response)
table(sade$Time)

library(dplyr)

sade@meta.data <- sade@meta.data %>%
  mutate(
    treatment_all_new = case_when(
      therapy == "anti-CTLA4"     ~ "CTLA4",
      therapy == "anti-CTLA4+PD1" ~ "PD1+CTLA4",
      therapy == "anti-PD1"       ~ "PD1",
      TRUE ~ NA_character_
    )
  )

table(sade$Response)
table(sade$Time)
table(sade$treatment_all_new)

obj_sade <- sade


### prepare huuh
t <- readRDS("/ix1/hzarour/Xueke/lag3_seurat_sharable_diet.rds")

if ("UpdateSeuratObject" %in% getNamespaceExports("Seurat")) {
  t <- UpdateSeuratObject(t)
}
if ("UpdateAssay" %in% getNamespaceExports("Seurat")) {
  for (a in Assays(t)) {
    t[[a]] <- UpdateAssay(t[[a]])
  }
}

## -------------------------
## 1) Subset CD8 clusters
## -------------------------
cd8_clusters <- c(
  "3 CD8 EM",
  "4 CD8 effector",
  "5 CD8 naive",
  "7 CD8 CM",
  "16 T-cell exhausted cycling"
)

huuh<- subset(t, subset = cluster %in% cd8_clusters)

table(huuh$overall)
table(huuh$timepoint)

huuh$Response <- ifelse(huuh$overall == "N", "NR", "R")



huuh$treatment_all_new <- "PD1+LAG3"

huuh$Time <- ifelse(huuh$timepoint== 0, "pre", "post")

obj_huuh <- huuh

table(obj_huuh$Time)
table(obj_huuh$Response)
table(obj_huuh$treatment_all_new)



print("trial 17169")
table(obj_17169$Time)
table(obj_17169$Response)
table(obj_17169$treatment_all_new)

print("trial vig")
table(obj_vig$Time)
table(obj_vig$Response)
table(obj_vig$treatment_all_new)

print("trial sade")
table(obj_sade$Time)
table(obj_sade$Response)
table(obj_sade$treatment_all_new)

print("trial huuh")
table(obj_huuh$Time)
table(obj_huuh$Response)
table(obj_huuh$treatment_all_new)

saveRDS(obj_17169,"/ix1/hzarour/Xueke/Maping/17169.rds")
saveRDS(obj_vig,"/ix1/hzarour/Xueke/Maping/vig.rds")
saveRDS(obj_sade,"/ix1/hzarour/Xueke/Maping/sade.rds")
saveRDS(obj_huuh,"/ix1/hzarour/Xueke/Maping/huuh.rds")


