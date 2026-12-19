# Fiji adapter. Scientific calculations come from the pinned SimpleCa2+ sources.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop('Expected engine directory, input CSV, settings TSV, output directory')
source(file.path(args[1], 'upstream', 'utils.R'))
source(file.path(args[1], 'upstream', 'response_protocols.R'))
source(file.path(args[1], 'upstream', 'responders.R'))
settings <- read.delim(args[3], header = FALSE, col.names = c('key', 'value'),
                       colClasses = 'character', quote = '', comment.char = '', check.names = FALSE)
if (anyDuplicated(settings$key)) stop('Duplicate settings')
s <- setNames(as.list(settings$value), settings$key)
num <- function(key) { v <- suppressWarnings(as.numeric(s[[key]])); if (length(v)!=1L || !is.finite(v)) stop(paste('Invalid',key)); v }
setting <- function(key, default='') if (is.null(s[[key]]) || is.na(s[[key]])) default else s[[key]]
progress <- function(p, text) { cat(sprintf('SIMPLECA\t%d\t%s\n', p, text)); flush.console() }
dir.create(args[4],recursive=TRUE,showWarnings=FALSE)
write <- function(x,name) write.csv(x,file.path(args[4],name),row.names=FALSE,na='')
canonical_calls <- function(x) x[,setdiff(names(x),c('Window_peak_local_dFF','Window_AUC_local_dFF_s')),drop=FALSE]
# The columns only the whole-trace estimator writes go last in every calls table, so each column of a sample_sd table
# keeps its place.
noise_columns_last <- function(x) {
  added <- intersect(c('Whole_trace_noise','Whole_trace_noise_samples','Noise_source'),names(x))
  x[,c(setdiff(names(x),added),added),drop=FALSE]
}
local_input <- function(key) {
  value <- setting(key)
  if (!nzchar(value) || basename(value)!=value) stop(paste('Expected snapshotted filename for',key))
  path <- file.path(args[4],value)
  if (!file.exists(path)) stop(paste('Missing',key))
  path
}
progress(5,'Reading full-precision measured fluorescence')
dt <- read.csv(args[2],check.names=FALSE,na.strings=c('','NA','NaN'),stringsAsFactors=FALSE)
if (ncol(dt)<2L || nrow(dt)<10L || names(dt)[1]!='Frame' || anyDuplicated(names(dt))) stop('Expected Frame and unique cell columns with at least 10 frames')
if (!identical(as.numeric(dt[[1]]),as.numeric(seq_len(nrow(dt))))) stop('Frames must be consecutive, starting at 1')
if (any(!vapply(dt[-1],function(x) is.numeric(x)||all(is.na(x)),logical(1)))) stop('Non-numeric fluorescence or timestamps')
first <- num('baseline_start'); last <- num('baseline_end')
if (first!=trunc(first)||last!=trunc(last)||first<1||last<first||last>=nrow(dt)) stop('Invalid normalization baseline range')
if (setting('input_mode')!='background_corrected_fluorescence') stop('Only unlifted background-corrected fluorescence is accepted')
if ('Time_s'%in%names(dt)) {
  time <- dt$Time_s
  if (any(!is.finite(time))||any(time<0)||any(diff(time)<=0)) stop('Time_s must contain finite, nonnegative, strictly increasing seconds')
  time_source <- 'explicit_timestamps'
} else {
  rate <- num('sampling_hz');if(rate<=0)stop('Frame rate must be positive')
  time <- (dt$Frame-1)/rate;time_source <- 'constant_fps'
}
cells <- setdiff(names(dt),c('Frame','Time_s'))
if (!length(cells)) stop('No registered cell columns')
registry <- NULL
if (nzchar(setting('roi_registry_file'))) {
  registry <- read.csv(local_input('roi_registry_file'),check.names=FALSE,stringsAsFactors=FALSE)
  needed <- c('Cell','Included_in_measurement','Exclusion_reason','Background_pixels')
  if (!all(needed%in%names(registry))||anyDuplicated(registry$Cell))stop('Invalid accepted-ROI registry')
  registry$Included_in_measurement <- tolower(as.character(registry$Included_in_measurement))%in%c('true','1','yes')
  if (!setequal(registry$Cell[registry$Included_in_measurement],cells))stop('ROI registry does not match measured cell columns')
}
# Optional correction for fading, off unless the settings name it. With it off nothing here runs and every output is
# what it was before this option existed.
# Why: in a recording that fades from frame 1 (bleaching, dye loss) a rise has to beat the fall before it reaches the
# threshold, more so in a dish that fades faster. How: the shape of the fade is taken from the recording itself, the
# size of it from each cell.
#  1. Each usable cell is divided by its F0 (mean of the normalization baseline frames). The typical cell is the median
#     of those traces at every frame.
#  2. The typical fade D(t) is 1 minus the least-squares non-increasing curve through the typical cell, scaled so that
#     the curve averages 1 over the baseline frames. A curve that can only fall cannot follow a response: where most
#     cells rise it stays flat, so a response common to the dish is left as it is.
#  3. Each cell gets one number a >= 0, how strongly it fades compared with the typical cell: the robust fit through
#     the origin of 1 - F/F0 on D(t) (10 Huber passes, then up to 10 Tukey biweight passes; the scale is the larger of
#     the cell's frame-to-frame noise and the MAD of its residuals, so a response counts as an outlier, not as fading).
#  4. The cell's fluorescence is divided by 1 - a * D(t). That curve averages 1 over the baseline frames and never
#     rises, so the correction can raise a later value but never lower it, and F0 stays where it was.
# Left as measured: every cell when the typical cell fades by less than 2 %, and a cell whose fitted fade passes 80 %.
# The run stops when fewer than 20 cells can be used, because a median of a few cells is no typical cell.
# Tried on the 16 recordings of 14 Dec 2026 only. Provisional.
FADING_METHOD <- 'typical_fade_scaled_per_cell'
FADING_MIN_CELLS <- 20L; FADING_MIN_TYPICAL <- 0.02; FADING_MAX_CELL <- 0.8
fading <- setting('fading_correction')
fading_extra <- character()
fading_amplitude <- function(z, d, sigma) {
  w <- rep(1, length(z)); a <- 0; r <- z; scale <- sigma
  for (pass in seq_len(10L)) {
    a <- max(0, sum(w * d * z) / max(sum(w * d * d), 1e-12)); r <- z - a * d
    scale <- max(sigma, 1.4826 * stats::median(abs(r - stats::median(r))))
    w <- ifelse(abs(r) <= 1.345 * scale, 1, 1.345 * scale / pmax(abs(r), 1e-12))
  }
  for (pass in seq_len(10L)) {
    u <- r / (4.685 * scale); w <- ifelse(abs(u) < 1, (1 - u * u)^2, 0)
    if (sum(w * d * d) < 0.2 * sum(d * d)) break
    a <- max(0, sum(w * d * z) / max(sum(w * d * d), 1e-12)); r <- z - a * d
  }
  a
}
if (nzchar(fading)) {
  if (fading != FADING_METHOD) stop(paste('Unknown fading correction:', fading))
  progress(7, 'Correcting for fading')
  frames_base <- seq.int(first, last)
  values <- as.matrix(dt[cells]); storage.mode(values) <- 'double'
  f0 <- colMeans(values[frames_base, , drop = FALSE], na.rm = TRUE)
  reason <- rep('', length(cells))
  reason[!is.finite(f0) | f0 <= 1e-6] <- 'F0 is not above zero'
  reason[!nzchar(reason) & colSums(!is.finite(values)) > 0] <- 'the trace has missing samples'
  if (!is.null(registry)) {
    with_background <- registry$Cell[is.finite(registry$Background_pixels) & registry$Background_pixels > 0]
    reason[!nzchar(reason) & !(cells %in% with_background)] <- 'the cell has no local background'
  }
  usable <- !nzchar(reason)
  if (sum(usable) < FADING_MIN_CELLS) stop(sprintf('The fading correction needs at least %d usable cells to find the typical fade; this recording has %d. Untick "Correct for fading" and run again.', FADING_MIN_CELLS, sum(usable)))
  relative <- sweep(values[, usable, drop = FALSE], 2, f0[usable], '/')
  typical <- apply(relative, 1, stats::median)
  curve <- -stats::isoreg(-typical)$yf
  curve <- curve / mean(curve[frames_base])
  typical_fade <- 1 - curve
  amplitude <- rep(NA_real_, length(cells)); corrected <- values
  if (max(typical_fade) < FADING_MIN_TYPICAL) {
    reason[usable] <- sprintf('the typical cell fades by less than %g %%', 100 * FADING_MIN_TYPICAL)
  } else for (j in which(usable)) {
    step <- diff(values[, j])
    sigma <- max(1.4826 * stats::median(abs(step - stats::median(step))) / sqrt(2), 1e-9) / f0[j]
    a <- fading_amplitude(1 - values[, j] / f0[j], typical_fade, sigma)
    amplitude[j] <- a
    divisor <- 1 - a * typical_fade
    if (min(divisor) > 1 - FADING_MAX_CELL) corrected[, j] <- values[, j] / divisor
    else reason[j] <- sprintf('the fitted fade passes %g %%', 100 * FADING_MAX_CELL)
  }
  done <- usable & !nzchar(reason)
  write(data.frame(Cell = cells, Status = ifelse(done, 'Corrected', 'Not corrected'), Reason = reason,
    Fade_relative_to_typical = amplitude,
    Fitted_fade_at_end_percent = 100 * amplitude * typical_fade[length(typical_fade)],
    F0_measured = f0, stringsAsFactors = FALSE), 'fading_correction.csv')
  write(data.frame(Frame = dt$Frame, Time = time, Typical_cell = typical, Typical_curve = curve,
    Typical_fade_percent = 100 * typical_fade, Cells = sum(usable)), 'fading_typical_cell.csv')
  for (j in which(done)) dt[[cells[j]]] <- corrected[, j]
  write(dt, 'fading_corrected_fluorescence.csv')
  fading_extra <- c(fading_correction_method = paste0('Before normalization each cell is divided by 1 - a * D(t). D(t): 1 minus the least-squares non-increasing curve through the median over cells of F/F0, the curve scaled to average 1 over the baseline frames. a >= 0: one number per cell, robust fit through the origin of 1 - F/F0 on D(t), 10 Huber passes then up to 10 Tukey biweight passes, scale the larger of the frame-to-frame noise and the MAD of the residuals. Left as measured: every cell when D stays below ', 100 * FADING_MIN_TYPICAL, ' %, a cell whose fitted fade passes ', 100 * FADING_MAX_CELL, ' %, a cell without F0, without all samples or without local background. Provisional.'),
    fading_typical_fade_at_end_percent = format(100 * typical_fade[length(typical_fade)], digits = 6),
    fading_cells_used_for_typical = as.character(sum(usable)), fading_cells_corrected = as.character(sum(done)),
    fading_cells_not_corrected = as.character(length(cells) - sum(done)),
    fading_files = 'fading_correction.csv (one row per cell), fading_typical_cell.csv (the typical cell and its curve), fading_corrected_fluorescence.csv (what was normalized); input_corrected_fluorescence.csv stays as measured')
}
normalized <- data.frame(Time=time)
quality <- metrics <- vector('list',length(cells))
for(i in seq_along(cells)) {
  result <- normalize_signal_trace(as.numeric(dt[[cells[i]]]),c(first,last),'corrected_fluorescence')
  q <- result$quality
  if(!is.null(registry)) {
    r <- registry[registry$Cell==cells[i],,drop=FALSE]
    if(!is.finite(r$Background_pixels)||r$Background_pixels<=0) {
      result$trace <- NULL;q$Status <- 'Excluded';q$Reason <- 'Local background unavailable for this ROI'
      q$QC_flags <- responder_qc_flags(q$QC_flags,'BACKGROUND_UNAVAILABLE')
    }
  }
  if(is.null(result$trace)) row <- empty_metrics_row() else {
    normalized[[cells[i]]] <- result$trace
    row <- calculate_cell_metrics(result$trace,time,c(first,last),data_is_dFF0=TRUE)
  }
  q <- cbind(Cell=cells[i],q,stringsAsFactors=FALSE)
  # Preserve familiar leading columns while keeping the full shared quality record.
  q <- q[,c('Cell','F0','Baseline_SD_raw','Status','Reason',setdiff(names(q),c('Cell','F0','Baseline_SD_raw','Status','Reason'))),drop=FALSE]
  quality[[i]] <- q
  metrics[[i]] <- cbind(q,Metric_status=if(is.finite(row$Peak_dFF0))'Available' else 'Unscorable',row)
  progress(10+floor(55*i/length(cells)),sprintf('Normalizing cell %d of %d',i,length(cells)))
}
qc <- do.call(rbind,quality);metrics <- do.call(rbind,metrics)
progress(70,'Validating the declared response protocol')
if(nzchar(setting('protocol_file'))) {
  protocol <- responder_import_protocol(local_input('protocol_file'))
} else {
  # Existing settings.tsv files retain the historical sample rule exactly.
  protocol <- responder_protocol(s$stimulus,num('stimulus_start'),num('stimulus_end'),
    num('response_baseline_seconds'),num('amplitude_floor'),num('noise_multiplier'),
    num('consecutive_samples'),NULL,control=identical(s$kcl_enabled,'true'),
    control_start=if(identical(s$kcl_enabled,'true'))num('kcl_start')else NULL,
    control_end=if(identical(s$kcl_enabled,'true'))num('kcl_end')else NULL)
}
# The noise behind the SD multiplier is part of the record. The legacy rule has one estimator, the sample SD of the
# baseline (responder_noise_rule). Settings that name another estimator than the protocol's own stop the run.
estimator <- if(responder_protocol_version(protocol)==1L)'sample_sd' else protocol$SD_estimator[1]
if(nzchar(setting('sd_estimator'))&&setting('sd_estimator')!=estimator)
  stop('The settings name the noise estimator ',setting('sd_estimator'),' but the protocol uses ',estimator)
invisible(responder_export_protocol(protocol,file.path(args[4],'protocol.json')))
applied <- responder_protocol_for_field(protocol,setting('recording'))
invisible(responder_export_protocol(applied,file.path(args[4],'applied_protocol.json')))
responders <- responder_field_results(normalized,cells,setting('recording'),protocol,cell_quality=qc)
if(responder_protocol_version(protocol)==1L)
  responders$calls <- responder_legacy_annotations(normalized,cells,setting('recording'),protocol,cell_quality=qc,legacy_result=responders)
# Canonical metric names describe fractional change for every supported indicator.
responders$calls <- canonical_calls(responders$calls)
responders$calls$Condition <- setting('condition');responders$calls$Biological_unit <- setting('biological_unit')
responders$calls <- noise_columns_last(responders$calls)
responders$counts$Condition <- setting('condition');responders$counts$Biological_unit <- setting('biological_unit')
write(metrics,'metrics.csv');write(normalized,'normalized_traces.csv');write(qc,'cell_quality.csv')
write(responders$calls,'responder_calls.csv');write(responders$counts,'responder_counts.csv')
window_columns <- c('Field','Cell','Role','Stimulus','Status','Reason','Eligible','Condition','Biological_unit','Baseline_start_s','Baseline_end_s','Stimulus_onset_s','Start_s','End_s','Peak_increase','Onset_s','Confirmation_s','Run_start_s','Run_end_s','Run_duration_s','Run_samples','Response_latency_s','Peak_latency_s','Window_peak_local_fraction','Window_AUC_fraction_s','Window_AUC_start_s','Window_AUC_end_s','Window_AUC_covered_s','Window_AUC_coverage_fraction','AUC_method','QC_flags')
write(responders$calls[,intersect(window_columns,names(responders$calls)),drop=FALSE],'window_metrics.csv')
flow <- data.frame(Field=setting('recording'),Accepted_ROIs=if(is.null(registry))length(cells)else nrow(registry),
  Premeasurement_excluded=if(is.null(registry))0L else sum(!registry$Included_in_measurement),Registered_for_analysis=length(cells),
  Normalization_valid=sum(qc$Status!='Excluded'),Normalization_excluded=sum(qc$Status=='Excluded'),Selection_basis=setting('selection_basis','Not recorded'),
  Note='Registered counts are measured cells; stimulus-specific evaluability is in responder_counts.csv')
write(flow,'cohort_flow.csv')
metadata <- data.frame(Field=setting('recording'),Replicate=setting('biological_unit'),Group=setting('condition','Unspecified condition'),stringsAsFactors=FALSE)
if(!nzchar(metadata$Group))metadata$Group <- 'Unspecified condition'
write(metadata,'recording_metadata.csv')
replication <- responder_replicate_summary(responders$counts,metadata)
if(!ncol(replication$replicates))replication$replicates <- data.frame(Group=character(),Replicate=character(),Stimulus=character(),Population=character(),Fields=integer(),Responded=integer(),Evaluable=integer(),Percent_responding=numeric())
if(!ncol(replication$groups))replication$groups <- data.frame(Group=character(),Stimulus=character(),Population=character(),Replicates_evaluable=integer(),Mean_replicate_percent=numeric(),SD_replicate_percent=numeric(),Cell_pooled_percent=numeric())
write(replication$replicates,'replicate_counts.csv');write(replication$groups,'group_counts.csv')
write(data.frame(Field=replication$unassigned_fields,Reason=rep('No independent biological-unit ID supplied',length(replication$unassigned_fields))),'unassigned_biological_units.csv')
progress(82,'Saving applied results and independent diagnostics')
if(nzchar(setting('sensitivity_file'))) {
  grid <- read.csv(local_input('sensitivity_file'),check.names=FALSE,stringsAsFactors=FALSE)
  diagnostic <- responder_sensitivity_results(normalized,cells,setting('recording'),protocol,grid,qc)
  write(noise_columns_last(canonical_calls(diagnostic$calls)),'sensitivity_calls.csv');write(diagnostic$counts,'sensitivity_counts.csv')
}
if(nzchar(setting('negative_control_file'))) {
  windows <- read.csv(local_input('negative_control_file'),check.names=FALSE,stringsAsFactors=FALSE)
  diagnostic <- responder_control_diagnostics(normalized,cells,setting('recording'),protocol,windows,qc)
  write(noise_columns_last(canonical_calls(diagnostic$calls)),'negative_control_calls.csv');write(diagnostic$counts,'negative_control_counts.csv')
}
# Cell SEM is descriptive. Biological-unit summaries are separate and never infer units from cell count.
traces <- as.matrix(normalized[-1]);finite <- is.finite(traces);n <- rowSums(finite)
avg <- if(ncol(traces))rowMeans(replace(traces,!finite,NA_real_),na.rm=TRUE)else rep(NA_real_,length(time))
sem <- if(ncol(traces))apply(traces,1,function(x)sd(x[is.finite(x)])/sqrt(sum(is.finite(x))))else rep(NA_real_,length(time))
write(data.frame(Time=time,Mean=avg,SEM=sem,N_Cells=n),'mean_trace.csv')
provenance <- read.delim(file.path(args[1],'provenance.tsv'),header=FALSE,col.names=c('key','value'),colClasses='character',quote='')
extra <- c(R_version=as.character(getRversion()),jsonlite_version=as.character(packageVersion('jsonlite')),
  protocol_schema_version=as.character(responder_protocol_version(protocol)),
  # engine_version scored this run; protocol_engine_version is the earliest engine release that defines the protocol's rule.
  engine_version=responder_engine_version(),protocol_engine_version=responder_protocol_engine_version(protocol),
  sd_estimator=estimator,noise_rule=responder_noise_rule(protocol),protocol_hash=responder_protocol_hash(protocol),applied_protocol_hash=responder_protocol_hash(applied),protocol_hash_algorithm='MD5 of canonical protocol JSON (identity, not a security signature)',
  time_source=time_source,normalization='(F-F0)/F0; fixed F0 mean of selected baseline frames',normalized_units='fraction',background='Already subtracted once by Fiji; no second subtraction',intensity_lift='None',
  AUC_interval='Legacy AUC: whole recording, signed net integral',Time_to_Peak_definition='Legacy peak: recording timestamp, not stimulus latency',
  window_metrics='Local prestimulus reference; observed samples in each declared response window; no extrapolation',
  QC_policy='Warnings retained; no automatic low-F0-to-SD or peak-outlier exclusion',denominator='Responded / (Responded + Did not respond); technical exclusions and unscorable records separate',
  replication='Cells are nested observations; biological-unit summaries require supplied IDs',diagnostics='Exploratory sensitivity and negative-control outputs do not replace applied results')
extra <- c(extra, fading_extra)
all_settings <- rbind(settings,provenance,data.frame(key=names(extra),value=unname(extra)))
all_settings <- all_settings[!duplicated(all_settings$key,fromLast=TRUE),,drop=FALSE]
write(all_settings,'analysis_manifest.csv')
writeLines('complete',file.path(args[4],'COMPLETE'))
progress(100,'Analysis complete')
