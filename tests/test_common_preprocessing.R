source("R/04_prepare_common.R")
raw <- read.delim("data/raw/brca_metabric_clinical_data.tsv", check.names = FALSE,
                  colClasses = "character", na.strings = c("", "NA"))
stopifnot(identical(metabric[names(raw)], raw), nrow(metabric) == 2509L,
          nrow(analysis_common) == 1815L,
          sum(analysis_common$event == 1L) == 1041L,
          sum(analysis_common$event == 0L) == 774L,
          identical(as.integer(table(analysis_common$node_group)), c(937L, 583L, 195L, 100L)),
          !is.ordered(analysis_common$node_group),
          identical(levels(analysis_common$node_group), c("0", "1-3", "4-9", "10+")),
          identical(levels(analysis_common$grade), c("1", "2", "3")),
          !is.ordered(analysis_common$grade),
          identical(levels(analysis_common$er), c("Negative", "Positive")),
          identical(levels(analysis_common$chemo), c("NO", "YES")),
          is.factor(analysis_common$cohort), is.double(analysis_common$age),
          all(analysis_common$time_months > 0))

# 팀원이 정의한 원본 열의 가용 조건으로 ID 집합을 독립적으로 대조한다.
cols <- c("Overall Survival (Months)", "Overall Survival Status",
          "Lymph nodes examined positive", "Age at Diagnosis", "Tumor Size",
          "Neoplasm Histologic Grade", "ER Status", "PR Status", "HER2 Status",
          "Chemotherapy", "Hormone Therapy")
keep <- complete.cases(raw[cols]) & as.numeric(raw[["Overall Survival (Months)"]]) > 0
expected_ids <- raw[["Patient ID"]][which(keep)]
stopifnot(identical(analysis_common$patient_id, expected_ids),
          !"MB-0284" %in% expected_ids,
          identical(analysis_common$patient_id, analysis_common[["Patient ID"]]))

# 모르는 범주가 조용히 NA가 되거나 중복 ID가 행을 늘리는 것을 막는다.
bad <- readRDS("data/processed/metabric_all_flagged.rds")
bad[["ER Status"]][1] <- "unrecognized"
stopifnot(inherits(try(prepare_common(bad, tempfile()), silent = TRUE), "try-error"))
bad <- readRDS("data/processed/metabric_all_flagged.rds")
bad[["Patient ID"]][2] <- bad[["Patient ID"]][1]
stopifnot(inherits(try(prepare_common(bad, tempfile()), silent = TRUE), "try-error"))
cat("PASS: original preservation, shared sample IDs, coding levels, unknown categories and duplicate IDs\n")
