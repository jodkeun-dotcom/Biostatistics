# 저장소 최상위 폴더에서 Rscript tests/test_week1_preprocessing.R
source("R/03_prepare_nodes_and_eligibility.R")

nodes <- parse_positive_nodes(c("0", "1", "3", "4", "9", "10", "45",
                                "", NA, "bad", "-1", "1.5", "Inf"))
stopifnot(identical(as.character(nodes$group),
                    c("0", "1-3", "1-3", "4-9", "4-9", "10+", "10+",
                      rep(NA_character_, 6))),
          sum(nodes$missing) == 2, sum(nodes$invalid) == 4,
          !is.ordered(nodes$group),
          identical(levels(nodes$group), c("0", "1-3", "4-9", "10+")))
status <- parse_os_status(c("1:DECEASED", "0:LIVING", "", NA, "unknown", "0", "1"))
stopifnot(identical(status$event, c(1L, 0L, rep(NA_integer_, 5))))

# 겹치는 결측을 중복 합산하지 않고 최초 제외 사유만 집계하는지 검증한다.
fixture <- data.frame(
  "Patient ID" = paste0("test-", 1:7),
  "Lymph nodes examined positive" = c("0", "1", "4", "10", "0", NA, "2.5"),
  time_months = c(NA, -1, 0, 12, 12, 12, 12),
  event = c(NA_integer_, 1L, 0L, 1L, NA_integer_, 1L, 0L), check.names = FALSE
)
fixture_out <- prepare_nodes_and_eligibility(fixture, tempfile("metabric-test-"))
stopifnot(identical(fixture_out$all$exclusion_reason,
                    c("time_missing_or_invalid", "time_negative", "time_zero", NA_character_,
                      "event_missing_or_unknown", "nodes_missing", "nodes_invalid")),
          nrow(fixture_out$basic) == 1L,
          fixture_out$basic[["Patient ID"]] == "test-4")

original <- readRDS("data/processed/metabric_os_time_event.rds")
stopifnot(identical(metabric[names(original)], original),
          nrow(metabric) == 2509L, nrow(analysis_basic) == 1904L,
          all(analysis_basic$time_months > 0),
          identical(as.integer(table(analysis_basic$node_group)), c(993L, 604L, 204L, 103L)),
          sum(analysis_basic$event == 1L) == 1104L,
          sum(analysis_basic$event == 0L) == 800L,
          sum(metabric$exclusion_reason == "time_zero", na.rm = TRUE) == 1L)
zero <- metabric[which(metabric$time_months == 0), ]
stopifnot(zero[["Patient ID"]] == "MB-0284", zero$event == 0L,
          as.character(zero$node_group) == "0", !zero$eligible_basic)
cat("PASS: group boundaries, unknown status, exclusive exclusions, raw preservation and actual counts\n")
