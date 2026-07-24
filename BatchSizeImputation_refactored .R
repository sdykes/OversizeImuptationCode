library(tidyverse)

con <- DBI::dbConnect(odbc::odbc(),    
                      Driver = "ODBC Driver 18 for SQL Server", 
                      Server = Sys.getenv("AZURE_SERVER"),
                      Database = Sys.getenv("AZURE_DATABASE"),  
                      UID = Sys.getenv("AZURE_UID"),   
                      PWD = Sys.getenv("AZURE_PWD"),
                      Port = 1433
)

GBV2024 <- DBI::dbGetQuery(con, "SELECT * FROM ma_Grader_BatchV")

DBI::dbDisconnect(con)

con <- DBI::dbConnect(
  odbc::odbc(),
  Driver            = "SnowflakeDSIIDriver",   
  Server            = Sys.getenv("SNOWFLAKE_SERVER"),
  warehouse         = Sys.getenv("SNOWFLAKE_WHOUSE"),
  UID               = Sys.getenv("SNOWFLAKE_UID"),
  Authenticator     = "snowflake_jwt",
  PRIV_KEY_FILE     = Sys.getenv("SNOWFLAKE_KEY_PATH"),
  PRIV_KEY_FILE_PWD = Sys.getenv("SNOWFLAKE_KEY_PWD")
)

BatchStats <- DBI::dbGetQuery(con, 
                              "SELECT 
    CASE
        WHEN START_TIME >= '2023-01-01 00:00:00' AND START_TIME < '2024-01-01 00:00:00' THEN 2023
        WHEN START_TIME >= '2024-01-01 00:00:00' AND START_TIME < '2025-01-01 00:00:00' THEN 2024
        WHEN START_TIME >= '2025-01-01 00:00:00' AND START_TIME < '2026-01-01 00:00:00' THEN 2025
        WHEN START_TIME >= '2026-01-01 00:00:00' AND START_TIME < '2027-01-01 00:00:00' THEN 2026
        ELSE 2022
    END AS SEASON
    ,BATCH_ID AS BATCH
    ,COUNT(MINOR) AS APPLE_COUNT
    ,AVG(MINOR) AS MEAN_EQ
    ,STDDEV(MINOR) AS SD_EQ
    ,AVG(MAJOR) AS MEAN_SL
    ,STDDEV(MAJOR) AS SD_SL
    ,AVG(MAJOR/MINOR) AS MEAN_ELONG
    ,STDDEV(MAJOR/MINOR) AS SD_ELONG
    ,COVAR_POP(MINOR,MAJOR/MINOR) AS COV
    ,AVG(WEIGHT) AS MEAN_MASS
    ,STDDEV(WEIGHT) AS SD_MASS
    ,AVG(VOLUME) AS MEAN_VOLUME
    ,STDDEV(VOLUME) AS SD_VOLUME
FROM ROCKIT_DATA_PROD.COMPAC.STG_COMPAC_BATCH
WHERE NOT (SIZER_GRADE_NAME IN ('Capture','Rcy','Capture ','Recycle','Doub','Doubles ','Capt','Ai','Leaf','Cap'))
AND NOT (SIZE_NAME IN ('test'))
AND MINOR > 30
AND MAJOR > 30
GROUP BY 
    CASE
        WHEN START_TIME >= '2023-01-01 00:00:00' AND START_TIME < '2024-01-01 00:00:00' THEN 2023
        WHEN START_TIME >= '2024-01-01 00:00:00' AND START_TIME < '2025-01-01 00:00:00' THEN 2024
        WHEN START_TIME >= '2025-01-01 00:00:00' AND START_TIME < '2026-01-01 00:00:00' THEN 2025
        WHEN START_TIME >= '2026-01-01 00:00:00' AND START_TIME < '2027-01-01 00:00:00' THEN 2026
        ELSE 2022
    END 
    ,BATCH_ID
ORDER BY 
    CASE
        WHEN START_TIME >= '2023-01-01 00:00:00' AND START_TIME < '2024-01-01 00:00:00' THEN 2023
        WHEN START_TIME >= '2024-01-01 00:00:00' AND START_TIME < '2025-01-01 00:00:00' THEN 2024
        WHEN START_TIME >= '2025-01-01 00:00:00' AND START_TIME < '2026-01-01 00:00:00' THEN 2025
        WHEN START_TIME >= '2026-01-01 00:00:00' AND START_TIME < '2027-01-01 00:00:00' THEN 2026
        ELSE 2022
    END 
    ,BATCH_ID")

MassCorrelation <- DBI::dbGetQuery(con,
                                   "
SELECT 
  EQ
  ,MASS
FROM 
  (
  SELECT
    MINOR AS EQ
    ,WEIGHT AS MASS
  FROM ROCKIT_DATA_PROD.COMPAC.STG_COMPAC_BATCH
  WHERE START_TIME > '2026-01-01 00:00:00.000'
  AND MINOR > 30
  AND WEIGHT > 50
)
SAMPLE BERNOULLI (1000000 ROWS)")

DBI::dbDisconnect(con)

# ------------------------------------------------------------------------- #
# Single source of truth for the oversize cutoff - was 71.8 in OSMassProp.R
# and 71.9 here previously. Pick one and use it everywhere.
# ------------------------------------------------------------------------- #
OS_CUTOFF <- 71.8

# ------------------------------------------------------------------------- #
# Base batch table
# ------------------------------------------------------------------------- #
GBV2026 <- GBV2024 |>
  filter(Presize == "Field bin",
         BatchStatus == "Closed",
         Season == 2026) |>
  select(GraderBatchID, GraderBatchNo, Grower, Orchard, RPIN,
         `Production site`, FieldBinsTipped, InputKgs, RejectKgs) |>
  mutate(GraderBatchNo = as.integer(GraderBatchNo))

# Batch-level diameter stats, with InputKgs attached for weighting when we
# roll them up to coarser levels
BatchSizeStats <- BatchStats |>
  rename(GraderBatchNo = BATCH) |>
  select(GraderBatchNo, MEAN_EQ, SD_EQ) |>
  inner_join(
    GBV2026 |> select(GraderBatchNo, Grower, Orchard, RPIN,
                       `Production site`, InputKgs),
    by = "GraderBatchNo"
  ) |>
  filter(!is.na(InputKgs))

################################################################################
#           Generate a function for the diameter to mass conversion            #
################################################################################
#
# Fit a power law curve relating diameter to mass - Do this once on a fixed set of data
#
fit_pow <- nls(MASS ~ k * EQ^b, data = MassCorrelation, start = list(k = 0.001, b = 3))

# ------------------------------------------------------------------------- #
# Correct pooled variance when aggregating batches into a group.
# Var(pooled) = E[within-batch variance] + Var(batch means)      (law of
# total variance) - a plain weighted.mean() of the SDs drops the second term
# and understates spread, which understates oversize mass again.
# ------------------------------------------------------------------------- #
wtd_var <- function(x, w) {
  ok <- !is.na(x) & !is.na(w)
  x <- x[ok]; w <- w[ok]
  m <- weighted.mean(x, w)
  sum(w * (x - m)^2) / sum(w)
}

pooled_stats <- function(data, group_vars) {
  data |>
    group_by(across(all_of(group_vars))) |>
    summarise(
      n_batches       = n(),
      # compute these under temp names first - if we assign MEAN_EQ here,
      # it shadows the per-batch column for every expression after it in
      # this same summarise() call, and wtd_var(MEAN_EQ, ...) below would
      # then see a length-1 scalar instead of the per-batch vector
      mean_of_means   = weighted.mean(MEAN_EQ, InputKgs, na.rm = TRUE),
      var_of_means    = wtd_var(MEAN_EQ, InputKgs),
      mean_within_var = weighted.mean(SD_EQ^2, InputKgs, na.rm = TRUE),
      .groups = "drop"
    ) |>
    mutate(
      MEAN_EQ = mean_of_means,
      SD_EQ   = sqrt(mean_within_var + var_of_means)
    ) |>
    select(-mean_of_means, -var_of_means, -mean_within_var)
}

# ------------------------------------------------------------------------- #
# Mass-weighted oversize proportion, reusing the diameter->mass power law fit
# and MassCorrelation data from OSMassProp.R (fit_pow, muD/sdD not needed
# here - each row supplies its own MEAN_EQ/SD_EQ as the diameter distribution
# to integrate over).
# ------------------------------------------------------------------------- #
os_mass_prop <- function(mean_eq, sd_eq, fit_pow, cutoff = OS_CUTOFF) {
  g <- function(d) predict(fit_pow, newdata = data.frame(EQ = d))
  map2_dbl(mean_eq, sd_eq, function(mu, sd) {
    if (is.na(mu) || is.na(sd)) return(NA_real_)
    total    <- integrate(function(d) g(d) * dnorm(d, mu, sd), 0, Inf)$value
    oversize <- integrate(function(d) g(d) * dnorm(d, mu, sd), cutoff, Inf)$value
    oversize / total
  })
}

# ------------------------------------------------------------------------- #
# Build stats at each fallback level once
# ------------------------------------------------------------------------- #
ProdSiteStats  <- pooled_stats(BatchSizeStats, c("RPIN", "Orchard", "Production site"))
OrchardStats   <- pooled_stats(BatchSizeStats, c("RPIN", "Orchard"))
PopStats       <- pooled_stats(BatchSizeStats, character(0))

# ------------------------------------------------------------------------- #
# One-pass waterfall: join every level as suffixed columns, then coalesce
# down the hierarchy from finest (Batch) to coarsest (Population).
# Adding a 5th level later is one more left_join + one more coalesce arg.
# ------------------------------------------------------------------------- #
OSProp <- GBV2026 |>
  left_join(
    BatchSizeStats |> select(GraderBatchNo, MEAN_EQ_b = MEAN_EQ, SD_EQ_b = SD_EQ),
    by = "GraderBatchNo"
  ) |>
  left_join(
    ProdSiteStats |> rename(MEAN_EQ_s = MEAN_EQ, SD_EQ_s = SD_EQ, n_s = n_batches),
    by = c("RPIN", "Orchard", "Production site")
  ) |>
  left_join(
    OrchardStats |> rename(MEAN_EQ_o = MEAN_EQ, SD_EQ_o = SD_EQ, n_o = n_batches),
    by = c("RPIN", "Orchard")
  ) |>
  mutate(
    MEAN_EQ = coalesce(MEAN_EQ_b, MEAN_EQ_s, MEAN_EQ_o, PopStats$MEAN_EQ),
    SD_EQ   = coalesce(SD_EQ_b,   SD_EQ_s,   SD_EQ_o,   PopStats$SD_EQ),
    Level = case_when(
      !is.na(MEAN_EQ_b) ~ "Batch",
      !is.na(MEAN_EQ_s) ~ "Production site",
      !is.na(MEAN_EQ_o) ~ "Orchard",
      TRUE              ~ "Population"
    ),
    OversizeProp = pnorm(OS_CUTOFF, mean = MEAN_EQ, sd = SD_EQ, lower.tail = FALSE),
    OS_mass_prop = os_mass_prop(MEAN_EQ, SD_EQ, fit_pow, OS_CUTOFF)
  ) |>
  select(-ends_with(c("_b", "_s", "_o")))

# OSProp now has, for every batch regardless of which level it was imputed
# from: MEAN_EQ, SD_EQ, Level (provenance), OversizeProp (count-based) and
# OS_mass_prop (mass-weighted) - consistent treatment across all four
# packsites, not just the one that produces raw sizer data.
