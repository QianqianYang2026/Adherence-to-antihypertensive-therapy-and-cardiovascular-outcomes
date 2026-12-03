# =============================================================================
# One-stage IPD meta-analysis of clinical outcomes by time-updated adherence,
# overall and by trial design
#
# Time-dependent Cox model stratified by trial:
#   Surv(tstart, tstop, event) ~ RAND_ARM * adherence_status + strata(TRIAL)
#                                + covariates + adherence_status:covariates
#
#   HR during lower adherence   = exp(RAND_ARM)
#   HR during higher adherence  = exp(RAND_ARM + RAND_ARM:adherence_status)
#   Ratio of HRs (higher/lower) = exp(RAND_ARM:adherence_status) (Wald test)
#
# Fitted without covariates (minimally adjusted) and with covariates (primary).
# Primary outcome: major cardiovascular disease (CVEVENT). Interaction P values
# for the five secondary outcomes are Hommel-adjusted within each group.
#
# Adherence: High = 1; Low or Discontinued = 0; Unassessed = excluded.
#
# Input (individual participant data; not publicly available):
#   participants.csv  one row per participant: TRIAL, PATIENT_ID, RAND_ARM
#                     (1 intervention, 0 comparator), STUDY_DESIGN, TFU (days),
#                     event indicators and times for each outcome (e.g. CVEVENT,
#                     TCVEVENT) and the baseline covariates listed below
#   adherence.csv     adherence assessments: PATID, TRIAL, time (days since
#                     randomisation), adherence_code (0 Low, 1 High,
#                     2 Discontinued, 3 Unassessed)
#
# Requires dplyr >= 1.1.0.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(survival)
})


# ---- Settings ----------------------------------------------------------------

data_dir <- "data"
out_path <- file.path("results", "one_stage")
dir.create(out_path, recursive = TRUE, showWarnings = FALSE)

trial_set <- c("IDNT", "ALLHAT", "ASCOT", "HIJCREATE", "AASK",
               "ACCORD", "PROGRESS", "SHEP", "SPRINT")

covariates <- c("AGE", "GENDER", "SBP_B", "SMOKE", "BMI", "HXCVD", "HXDM", "RXANTIHY")

CODE_LOW        <- 0L
CODE_HIGH       <- 1L
CODE_DISCON     <- 2L
CODE_UNASSESSED <- 3L

PRIMARY_OUTCOME    <- "CVEVENT"
SECONDARY_OUTCOMES <- c("STROKE", "CHD", "HF", "CVDDEATH", "DEATH")
GROUP_ORDER        <- c("OVERALL", "placebo_control", "intensity", "drug_comparison")


# ---- Participants --------------------------------------------------------------

participants <- read_csv(file.path(data_dir, "participants.csv"), show_col_types = FALSE) %>%
  mutate(TRIAL = if_else(TRIAL == "ASCOT-BPLA", "ASCOT", as.character(TRIAL))) %>%
  filter(TRIAL %in% trial_set) %>%
  mutate(
    PATIENT_ID = as.character(PATIENT_ID),
    NEWID      = paste0(TRIAL, "_", PATIENT_ID),
    RAND_ARM   = suppressWarnings(as.numeric(as.character(RAND_ARM)))
  ) %>%
  filter(RAND_ARM %in% c(0, 1)) %>%
  mutate(
    trial_type = case_when(
      TRIAL == "AASK"                                   ~ "intensity",
      TRIAL %in% c("IDNT", "SHEP")                      ~ "placebo_control",
      STUDY_DESIGN == "Active vs placebo"               ~ "placebo_control",
      STUDY_DESIGN == "Comparing drug classes"          ~ "drug_comparison",
      STUDY_DESIGN == "Comparing treatment intensities" ~ "intensity"
    )
  )


# ---- Time-updated adherence -------------------------------------------------------

adh <- read_csv(file.path(data_dir, "adherence.csv"), show_col_types = FALSE) %>%
  mutate(
    TRIAL          = if_else(TRIAL == "ASCOT-BPLA", "ASCOT", as.character(TRIAL)),
    PATIENT_ID     = as.character(PATID),
    NEWID          = paste0(TRIAL, "_", PATIENT_ID),
    time           = as.numeric(time),
    adherence_code = as.integer(adherence_code)
  ) %>%
  filter(
    TRIAL %in% trial_set,
    !is.na(PATIENT_ID),
    !is.na(time),
    time >= 0,
    adherence_code %in% c(CODE_LOW, CODE_HIGH, CODE_DISCON, CODE_UNASSESSED)
  ) %>%
  semi_join(participants, by = c("NEWID", "TRIAL")) %>%
  select(NEWID, TRIAL, PATIENT_ID, time, adherence_code) %>%
  arrange(NEWID, time) %>%
  distinct(NEWID, time, .keep_all = TRUE)

## In trials with no adherence assessment at randomisation, participants are
## assumed to have higher adherence until their first assessment. In the other
## trials, time before a participant's first assessment is unassessed.
trials_with_time0    <- adh %>% filter(time == 0) %>% distinct(TRIAL) %>% pull(TRIAL)
trials_without_time0 <- setdiff(unique(participants$TRIAL), trials_with_time0)

initial_high <- participants %>%
  filter(TRIAL %in% trials_without_time0) %>%
  distinct(NEWID, TRIAL, PATIENT_ID) %>%
  mutate(time = 0, adherence_code = CODE_HIGH)

adh <- bind_rows(adh, initial_high) %>%
  arrange(NEWID, time) %>%
  distinct(NEWID, time, .keep_all = TRUE) %>%
  mutate(
    adh_value = case_when(
      adherence_code == CODE_HIGH                  ~ 1L,
      adherence_code %in% c(CODE_LOW, CODE_DISCON) ~ 0L,
      TRUE                                         ~ NA_integer_
    )
  )


# ---- Follow-up -------------------------------------------------------------------------

follow_up_summary <- participants %>%
  filter(!is.na(TFU), TFU > 0) %>%
  summarise(
    median_followup_years = median(TFU / 365.25, na.rm = TRUE),
    q1_followup_years     = quantile(TFU / 365.25, 0.25, na.rm = TRUE),
    q3_followup_years     = quantile(TFU / 365.25, 0.75, na.rm = TRUE)
  )

write.csv(follow_up_summary, file.path(out_path, "follow_up_timevarying_4state.csv"), row.names = FALSE)


# ---- Helpers -------------------------------------------------------------------------------

format_hr <- function(beta, se) {
  if (!is.finite(beta) || !is.finite(se)) return(NA_character_)
  sprintf("%.2f (%.2f, %.2f)", exp(beta), exp(beta - 1.96 * se), exp(beta + 1.96 * se))
}

## Hommel adjustment across the secondary outcomes only (primary outcome left NA)
hommel_secondary_only <- function(p, outcome) {
  out <- rep(NA_real_, length(p))
  idx <- which(outcome %in% SECONDARY_OUTCOMES & !is.na(p))
  if (length(idx) > 0) out[idx] <- p.adjust(p[idx], method = "hommel")
  out
}


# ---- Time-dependent Cox model ------------------------------------------------------------
# Lower adherence is the reference level, so RAND_ARM is the treatment effect
# during lower adherence and the interaction term is log(RHR).

run_tdc_analysis <- function(cox_data, covs = NULL) {

  cox_data <- cox_data %>%
    mutate(adherence_status = factor(adherence_status, levels = c(0, 1), labels = c("Low", "High")))

  covariate_terms <- if (length(covs) > 0) {
    paste0(" + ", paste(covs, collapse = " + "),
           " + ", paste(paste0("adherence_status:", covs), collapse = " + "))
  } else {
    ""
  }

  model_formula <- as.formula(paste0(
    "Surv(tstart, tstop, event) ~ RAND_ARM * adherence_status + strata(TRIAL)", covariate_terms
  ))

  result <- function(hr_high = NA_character_, hr_low = NA_character_, rhr = NA_character_,
                     p = NA_real_, note = "") {
    tibble(
      HR_High_Adh    = hr_high,
      HR_Low_Adh     = hr_low,
      RHR            = rhr,
      RHR_definition = "HR(High adherence) / HR(Low adherence)",
      P_Interaction  = p,
      note           = note
    )
  }

  model <- tryCatch(coxph(model_formula, data = cox_data, na.action = na.omit), error = function(e) e)
  if (inherits(model, "error")) return(result(note = paste("Fit error:", conditionMessage(model))))

  beta     <- coef(model)
  V        <- vcov(model)
  int_term <- intersect(c("RAND_ARM:adherence_statusHigh", "adherence_statusHigh:RAND_ARM"), names(beta))[1]
  if (!"RAND_ARM" %in% names(beta) || is.na(int_term)) {
    return(result(note = "High/Low interaction term not estimable"))
  }

  b_low  <- beta[["RAND_ARM"]]
  se_low <- sqrt(V["RAND_ARM", "RAND_ARM"])
  b_high <- b_low + beta[[int_term]]
  se_high <- sqrt(V["RAND_ARM", "RAND_ARM"] + V[int_term, int_term] + 2 * V["RAND_ARM", int_term])
  b_rhr  <- beta[[int_term]]
  se_rhr <- sqrt(V[int_term, int_term])

  result(
    hr_high = format_hr(b_high, se_high),
    hr_low  = format_hr(b_low, se_low),
    rhr     = format_hr(b_rhr, se_rhr),
    p       = 2 * pnorm(abs(b_rhr / se_rhr), lower.tail = FALSE)
  )
}


run_cox_loop <- function(participant_data, adherence_data, label) {

  all_results <- list()

  for (outcome in c(PRIMARY_OUTCOME, SECONDARY_OUTCOMES)) {

    time_var <- paste0("T", outcome)

    survival_data <- participant_data %>%
      select(all_of(unique(c("NEWID", "TRIAL", time_var, outcome, "RAND_ARM", covariates)))) %>%
      mutate(
        .tstop = as.numeric(.data[[time_var]]),
        .event = as.integer(.data[[outcome]] == 1)
      ) %>%
      filter(!is.na(.tstop), .tstop > 0) %>%
      distinct(NEWID, .keep_all = TRUE)

    if (nrow(survival_data) == 0) next

    adh_outcome <- adherence_data %>%
      filter(TRIAL %in% unique(survival_data$TRIAL)) %>%
      semi_join(survival_data, by = "NEWID") %>%
      select(NEWID, time, adh_value) %>%
      distinct(NEWID, time, .keep_all = TRUE)

    if (nrow(adh_outcome) == 0) next

    ## Follow-up split at each adherence change point. na.rm = FALSE keeps
    ## explicit Unassessed records, so they end the preceding High/Low period.
    cox_data <- tmerge(survival_data, survival_data, id = NEWID,
                       tstart = 0, tstop = .tstop, event = event(.tstop, .event))
    cox_data <- tmerge(cox_data, adh_outcome, id = NEWID,
                       adherence_status = tdc(time, adh_value, init = NA_integer_),
                       options = list(na.rm = FALSE)) %>%
      mutate(duration_days = as.numeric(tstop - tstart))

    n_events <- function(state, arm) {
      with(cox_data, sum(event == 1 & adherence_status == state & RAND_ARM == arm, na.rm = TRUE))
    }
    person_years <- function(state, arm) {
      with(cox_data, sum(duration_days[adherence_status == state & RAND_ARM == arm], na.rm = TRUE)) / 365.25
    }

    all_results[[outcome]] <- cross_join(
      run_tdc_analysis(cox_data),
      run_tdc_analysis(cox_data, covs = covariates),
      suffix = c("_Unadjusted", "_Adjusted")
    ) %>%
      mutate(
        Outcome                      = outcome,
        Group                        = label,
        N_Total                      = n_distinct(survival_data$NEWID),
        Events_Total                 = sum(survival_data$.event == 1, na.rm = TRUE),
        N_Intervention               = n_distinct(survival_data$NEWID[survival_data$RAND_ARM == 1]),
        Events_Intervention          = sum(survival_data$.event[survival_data$RAND_ARM == 1] == 1, na.rm = TRUE),
        N_Comparator                 = n_distinct(survival_data$NEWID[survival_data$RAND_ARM == 0]),
        Events_Comparator            = sum(survival_data$.event[survival_data$RAND_ARM == 0] == 1, na.rm = TRUE),
        Events_High_Adh_Intervention = n_events(1, 1),
        Events_High_Adh_Comparator   = n_events(1, 0),
        Events_Low_Adh_Intervention  = n_events(0, 1),
        Events_Low_Adh_Comparator    = n_events(0, 0),
        PY_High_Adh_Intervention     = person_years(1, 1),
        PY_High_Adh_Comparator       = person_years(1, 0),
        PY_Low_Adh_Intervention      = person_years(0, 1),
        PY_Low_Adh_Comparator        = person_years(0, 0),
        .before = 1
      )
  }

  if (length(all_results) == 0) return(NULL)

  bind_rows(all_results) %>%
    mutate(
      P_Interaction_Unadjusted_Hommel = hommel_secondary_only(P_Interaction_Unadjusted, Outcome),
      P_Interaction_Adjusted_Hommel   = hommel_secondary_only(P_Interaction_Adjusted, Outcome)
    )
}


# ---- Run overall and by trial design -----------------------------------------------------------

cox_overall <- run_cox_loop(participants, adh, "OVERALL")

cox_by_type <- lapply(intersect(GROUP_ORDER[-1], unique(na.omit(participants$trial_type))), function(tt) {
  participants_tt <- filter(participants, trial_type == tt)
  run_cox_loop(participants_tt, filter(adh, NEWID %in% participants_tt$NEWID), tt)
})

cox_results <- bind_rows(cox_overall, bind_rows(cox_by_type)) %>%
  arrange(match(Group, GROUP_ORDER), match(Outcome, c(PRIMARY_OUTCOME, SECONDARY_OUTCOMES))) %>%
  relocate(Group, Outcome)

write.csv(cox_results, file.path(out_path, "time_dependent_final_by_type_4state.csv"),
          row.names = FALSE, na = "")
