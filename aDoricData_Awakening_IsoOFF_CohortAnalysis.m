%% Awakening cohort – full-trace %dF/F & z aligned to iso-OFF
%  Assumes Doric .doric (HDF5) files with:
%    - 465 functional channel (2 or 4 depending on Sensor)
%    - 405 isosbestic channel (1)
%    - ConsoleTime as the last channel
%
%  You can point it to: K:\ZACH\In vivo\nLightGh Project\Awakening\nLightG2b

clear; clc;

%% -------- User parameters --------
iso_off_s      = 15;   % time (in ConsoleTime seconds) when you turn OFF isoflurane
baseline_pre_s = 10;    % use this many seconds *before iso-OFF* for baseline (z-score)
lp_Hz          = 3;      % low-pass for demodulated channels
smooth_plot_s  = 2;      % smoothing for display only (per-mouse + cohort)
MAXPLOTPTS     = 20000;  % max points for plotting
FIGW = 950; FIGH = 320;

% Optional: for cohort plots, restrict x-axis window around iso-OFF
cohort_xmin_s = -14;   % or -10 if you want to ignore very early stuff
cohort_xmax_s = 105;   % full length after iso OFF

% Colors
lineCol  = [0.12 0.60 0.24];
shadeCol = [0.80 0.93 0.85];

%% -------- Select root folder --------
root = uigetdir('', 'Select Awakening root folder (e.g. nLightG2b)');
if isequal(root,0) || ~isfolder(root)
    error('Folder not found or not selected.');
end

% Find Doric files recursively
files = dir(fullfile(root, '**', '*.doric'));
if isempty(files)
    error('No .doric files found under: %s', root);
end
fprintf('Found %d Doric files under:\n%s\n\n', numel(files), root);

% Output folder
out = fullfile(root, 'Awakening_Cohort_Analysis_isoOFF');
if ~isfolder(out), mkdir(out); end

%% -------- Containers for cohort --------
mouseNames = strings(0,1);
mouseSlugs = strings(0,1);

FULL_t_rel  = {};   % per-mouse time relative to iso-OFF (t_rel = t - iso_off_s)
FULL_dFFpct = {};   % per-mouse %dF/F
FULL_z      = {};   % per-mouse z-score

Fs_list = nan(numel(files),1);

%% -------- Per-mouse loop --------
for i = 1:numel(files)
    fpath = fullfile(files(i).folder, files(i).name);
    [~, baseName, ~] = fileparts(fpath);
    fprintf('Loading %d/%d: %s\n', i, numel(files), baseName);

    %% ----------- Load Doric file (HDF5 .doric loader) -----------
    filename = fpath;

    DoricInfo = h5info(filename);
    nChan     = numel(DoricInfo.Groups.Groups.Groups);
    DoricData = cell(nChan, 2);

    for ch = 1:nChan
        DoricData{ch,1} = DoricInfo.Groups.Groups.Groups(ch).Datasets.Name;
        datasetPath = sprintf('%s/%s', ...
            DoricInfo.Groups.Groups.Groups(ch).Name, ...
            DoricInfo.Groups.Groups.Groups(ch).Datasets.Name);
        DoricData{ch,2} = h5read(filename, datasetPath);
    end

    % Determine channels (your rule)
    % If the filename ends in 'R' -> functional is channel 4
    % Else                         functional is channel 2
    Sensor = filename;
    if Sensor(end) == 'R'
        FunctionalSignal_demodulated_channel = 4;
    else
        FunctionalSignal_demodulated_channel = 2;
    end

    IsosbesticSignal_demodulated_channel = 1;
    ConsoleTime_channel = size(DoricData,1);   % last channel

    % Extract raw vectors
    f465 = DoricData{FunctionalSignal_demodulated_channel, 2}(:);
    f405 = DoricData{IsosbesticSignal_demodulated_channel, 2}(:);
    t    = DoricData{ConsoleTime_channel, 2}(:);

    % Basic sanity
    t    = t(:);
    f465 = f465(:);
    f405 = f405(:);
    L    = min([numel(t), numel(f465), numel(f405)]);
    t    = t(1:L);
    f465 = f465(1:L);
    f405 = f405(1:L);

    % Time relative to iso-OFF
    t_rel = t - iso_off_s;   % now t_rel = 0 at iso-OFF

    % Mouse name from folder
    [~, parentName] = fileparts(files(i).folder);
    mname = parentName;                     % e.g. "mouse037Zach"
    mslug = regexprep(mname,'[^\w\-]+','_');

    mouseNames(end+1) = string(mname);
    mouseSlugs(end+1) = string(mslug);

    %% --- Sampling rate ---
    dt_valid = diff(t);
    dt_valid = dt_valid(dt_valid > 0 & isfinite(dt_valid));
    if isempty(dt_valid)
        warning('Bad time vector for %s, skipping.', baseName);
        continue;
    end
    Fs = 1/median(dt_valid);
    Fs_list(i) = Fs;
   
    %% --- Raw 465 & 405 plot (Y-shifted), absolute time t ---
    %% --- Raw 465 & 405 plot (Y-shifted), absolute time t ---
    nPlotRaw = numel(t);
    if nPlotRaw < 2
        warning('Too few time points for raw plot in %s — skipping raw plot.', mname);
    else
        if nPlotRaw > MAXPLOTPTS
            idxR = round(linspace(1, nPlotRaw, MAXPLOTPTS));
        else
            idxR = 1:nPlotRaw;
        end
    
        % keep only indices where time and signals are finite
        t_all    = t(idxR);
        validRaw = isfinite(t_all) & isfinite(f465(idxR)) & isfinite(f405(idxR));
    
        if nnz(validRaw) < 2
            warning('No valid finite samples for raw plot in %s — skipping raw plot.', mname);
        else
            tR_idx = idxR(validRaw);
            tR     = t_all(validRaw);
    
            % light smoothing for display
            kSmoothRaw = max(1, round(smooth_plot_s * Fs));
            f465_s = movmean(f465, kSmoothRaw, 'omitnan');
            f405_s = movmean(f405, kSmoothRaw, 'omitnan');
            f465R  = f465_s(tR_idx);
            f405R  = f405_s(tR_idx);
    
            % simple Y-shift so 405 sits near 465 (keeps visual overlap)
            offset405   = mean(f465R,'omitnan') - mean(f405R,'omitnan');
            f405R_shift = f405R + offset405;
    
            % y-limits from both signals
            ymin_raw = min([f465R; f405R_shift], [], 'omitnan');
            ymax_raw = max([f465R; f405R_shift], [], 'omitnan');
            if ~isfinite(ymin_raw) || ~isfinite(ymax_raw) || ymin_raw==ymax_raw
                ymin_raw = -1; ymax_raw = 1;
            end
            pad_raw = 0.05 * (ymax_raw - ymin_raw + eps);
            yl_raw  = [ymin_raw - pad_raw, ymax_raw + pad_raw];
    
            fig = figure('Color','w','Units','pixels','Position',[100 100 FIGW FIGH],'Renderer','painters');
            hold on;
            ylim(yl_raw);
            xlim([tR(1), tR(end)]);
    
            % mark iso-OFF time (15 s in console time)
            plot([iso_off_s iso_off_s], yl_raw, '--', 'Color',[0.5 0.5 0.5], 'LineWidth',1.2);
    
            % raw signals
            plot(tR, f465R,       'Color', [0.20 0.80 0.20], 'LineWidth', 1.5);  % greenish 465
            plot(tR, f405R_shift, 'Color', [0.65 0.40 0.90], 'LineWidth', 1.5);  % purple 405 (shifted)
    
            xlabel('time, s');
            ylabel('a.u.');
            title(sprintf('Y-shifted Raw Signals 465 and 405\n%s', mname), 'Interpreter','none');
            legend({'iso OFF','Functional (465nm)','Isosbestic (405nm, shifted)'}, ...
                   'Location','best','Box','off');
    
            grid on; box on;
            set(fig,'PaperPositionMode','auto');
    
            savefig(fig, fullfile(out, sprintf('%s_raw_465_405.fig', mslug)));
            exportgraphics(fig, fullfile(out, sprintf('%s_raw_465_405.pdf', mslug)), 'ContentType','vector');
            close(fig);
        end
    end

    %% --- Low-pass filter ---
    try
        [b,a] = butter(3, lp_Hz/(Fs/2), 'low');
        x465 = filtfilt(b,a,f465);
        x405 = filtfilt(b,a,f405);
    catch
        win = max(3, round(Fs/lp_Hz));
        x465 = movmean(f465,win,'omitnan');
        x405 = movmean(f405,win,'omitnan');
    end

    %% --- Regression & %ΔF/F --- entire trace
    % p       = polyfit(x405, x465, 1);    % x465 ≈ a*x405 + b
    % Ffit    = polyval(p, x405);
    % dFF_pct = 100 * (x465 - Ffit) ./ Ffit;
    %% --- Regression & %ΔF/F (fit only on baseline window before iso-OFF) ---
    % baseline window in relative time: [-baseline_pre_s, 0]  e.g. [-10, 0] s
    reg_mask = (t_rel >= -baseline_pre_s) & (t_rel <= 0) & ...
               isfinite(x405) & isfinite(x465);
    
    if nnz(reg_mask) < 10
        warning('Not enough baseline points for regression in %s; using full trace.', mname);
        reg_mask = isfinite(x405) & isfinite(x465);
    end
    
    p    = polyfit(x405(reg_mask), x465(reg_mask), 1);   % fit only baseline
    Ffit = polyval(p, x405);                             % apply to full trace
    
    dFF_pct = 100 * (x465 - Ffit) ./ Ffit;

    %% --- z-score using baseline BEFORE iso-OFF ---
    % baseline: t_rel in [-baseline_pre_s, 0)
    base_mask = (t_rel >= -baseline_pre_s) & (t_rel < 0);
    if ~any(base_mask)
        warning('No baseline window [-%ds,0) relative to iso-OFF for %s; using whole trace.', ...
            baseline_pre_s, mname);
        base_mask = isfinite(dFF_pct);
    end
    mu0 = mean(dFF_pct(base_mask), 'omitnan');
    sd0 = std(dFF_pct(base_mask),0,'omitnan');
    sd0 = max(sd0, eps);
    z_full = (dFF_pct - mu0) / sd0;

    %% --- Store full traces (relative time) for cohort ---
    FULL_t_rel{end+1}  = t_rel(:).';
    FULL_dFFpct{end+1} = dFF_pct(:).';
    FULL_z{end+1}      = z_full(:).';

    %% --- Save per-mouse CSV (time relative to iso-OFF) ---
    Tmouse = table(t_rel(:), dFF_pct(:), z_full(:), ...
        'VariableNames', {'time_from_isoOFF_s','dFF_pct','z_full'});
    writetable(Tmouse, fullfile(out, sprintf('%s_fulltrace_isoOFF.csv', mslug)));

    %% --- Per-mouse plot (%ΔF/F vs time from iso-OFF) ---
    nPlot = numel(t_rel);
    if nPlot > MAXPLOTPTS
        idxP = round(linspace(1,nPlot,MAXPLOTPTS));
    else
        idxP = 1:nPlot;
    end
    tP = t_rel(idxP);

    kSmooth = max(1, round(smooth_plot_s * Fs));
    yPlot   = movmean(dFF_pct, kSmooth, 'omitnan');
    yP      = yPlot(idxP);

    ymin = min(yP(isfinite(yP)));
    ymax = max(yP(isfinite(yP)));
    if ~isfinite(ymin) || ~isfinite(ymax) || ymin==ymax
        ymin = -1; ymax = 1;
    end
    pad = 0.05 * (ymax - ymin + eps);
    yl  = [ymin-pad, ymax+pad];

    fig = figure('Color','w','Units','pixels','Position',[100 100 FIGW FIGH],'Renderer','painters');
    hold on;
    % optional shading: mark iso-OFF at t=0
    ySpan = [yl(1), yl(2)];
    plot([0 0], ySpan, '--', 'Color',[0.5 0.5 0.5], 'LineWidth', 1.2);

    plot(tP, yP, 'Color', lineCol, 'LineWidth', 1.8);
    xlabel('Time from iso-OFF (s)');
    ylabel('% \DeltaF/F');
    title(sprintf('%s – awakening session (aligned to iso-OFF)', mname), 'Interpreter','none');
    ylim(yl);
    grid on; box on;
    set(fig,'PaperPositionMode','auto');

    savefig(fig, fullfile(out, sprintf('%s_fulltrace_dFF_isoOFF.fig', mslug)));
    exportgraphics(fig, fullfile(out, sprintf('%s_fulltrace_dFF_isoOFF.pdf', mslug)), 'ContentType','vector');
    close(fig);
end

fprintf('Finished per-mouse processing.\n');

%% -------- Cohort alignment (full traces, iso-OFF aligned) --------
%% -------- Cohort alignment (full traces, iso-OFF aligned) --------
if isempty(FULL_t_rel)
    warning('No valid mice collected for cohort.');
    return;
end

nM = numel(FULL_t_rel);

% Build common cohort timebase in t_rel (cleaned)
t_starts = nan(nM,1);
t_ends   = nan(nM,1);
dts      = nan(nM,1);

for ii = 1:nM
    ti = FULL_t_rel{ii};
    if isempty(ti), continue; end

    % keep only finite values
    ti = ti(isfinite(ti));
    if numel(ti) < 2
        continue;
    end

    ti = ti(:)';  % row
    t_starts(ii) = ti(1);
    t_ends(ii)   = ti(end);

    dd = diff(ti);
    dd = dd(isfinite(dd) & dd > 0);
    if ~isempty(dd)
        dts(ii) = median(dd);
    end
end

validM = isfinite(t_starts) & isfinite(t_ends) & isfinite(dts);
if ~any(validM)
    warning('Cohort grid could not be built: no valid time bounds or dt (after cleaning).');
    return;
end

t_min = max(t_starts(validM));
t_max = min(t_ends(validM));

if ~isfinite(t_min) || ~isfinite(t_max) || t_max <= t_min
    warning('Cohort grid could not be built (bad t_min/t_max).');
    return;
end

dtMed = median(dts(validM));
tCoh  = t_min:dtMed:t_max;

% Interpolate each mouse onto cohort grid
D  = nan(nM, numel(tCoh));
Z  = nan(nM, numel(tCoh));

for ii = 1:nM
    ti = FULL_t_rel{ii};
    vi_d = FULL_dFFpct{ii};
    vi_z = FULL_z{ii};

    % clean finite time & signals
    m = isfinite(ti) & isfinite(vi_d) & isfinite(vi_z);
    ti   = ti(m);
    vi_d = vi_d(m);
    vi_z = vi_z(m);

    if numel(ti) < 2, continue; end

    try
        D(ii,:) = interp1(ti, vi_d, tCoh, 'linear','extrap');
        Z(ii,:) = interp1(ti, vi_z, tCoh, 'linear','extrap');
    catch
        % leave NaNs
    end
end

% Cohort stats
nnD = sum(isfinite(D),1);
nnZ = sum(isfinite(Z),1);
coh_dFF     = mean(D,1,'omitnan');
coh_dFF_sem = std(D,1,1,'omitnan') ./ sqrt(max(nnD,1));

coh_z     = mean(Z,1,'omitnan');
coh_z_sem = std(Z,1,1,'omitnan') ./ sqrt(max(nnZ,1));

% Trim cohort to desired window around iso-OFF (if it exists)
maskWindow = (tCoh >= cohort_xmin_s) & (tCoh <= cohort_xmax_s);
if any(maskWindow)
    tCoh        = tCoh(maskWindow);
    coh_dFF     = coh_dFF(maskWindow);
    coh_dFF_sem = coh_dFF_sem(maskWindow);
    coh_z       = coh_z(maskWindow);
    coh_z_sem   = coh_z_sem(maskWindow);
end

% Save cohort CSVs
writetable(table(tCoh(:), coh_dFF(:), coh_dFF_sem(:), ...
    'VariableNames',{'time_from_isoOFF_s','dFF_mean_pct','dFF_sem_pct'}), ...
    fullfile(out,'cohort_fulltrace_dFF_isoOFF.csv'));

writetable(table(tCoh(:), coh_z(:), coh_z_sem(:), ...
    'VariableNames',{'time_from_isoOFF_s','z_mean','z_sem'}), ...
    fullfile(out,'cohort_fulltrace_z_isoOFF.csv'));

%% -------- Simple average traces (mean only) --------

disp('--- Making simple cohort mean plots (ΔF/F and z) ---');

% --- Simple ΔF/F average ---
fig = figure('Color','w','Units','pixels','Position',[200 200 900 300],'Renderer','painters');
plot(tCoh, coh_dFF, 'Color', [0.10 0.60 0.20], 'LineWidth', 2);
xlabel('Time from iso-OFF (s)');
ylabel('% \DeltaF/F');
title('Cohort Average ΔF/F (mean only)');
grid on; box on;
set(fig,'PaperPositionMode','auto');

savefig(fig, fullfile(out, 'Cohort_mean_dFF_simple.fig'));
exportgraphics(fig, fullfile(out, 'Cohort_mean_dFF_simple.pdf'), 'ContentType','vector');
close(fig);

% --- Simple z-score average ---
fig = figure('Color','w','Units','pixels','Position',[200 550 900 300],'Renderer','painters');
plot(tCoh, coh_z, 'Color', [0.10 0.60 0.20], 'LineWidth', 2);
xlabel('Time from iso-OFF (s)');
ylabel('z-score');
title('Cohort Average z-score (mean only)');
grid on; box on;
set(fig,'PaperPositionMode','auto');

savefig(fig, fullfile(out, 'Cohort_mean_z_simple.fig'));
exportgraphics(fig, fullfile(out, 'Cohort_mean_z_simple.pdf'), 'ContentType','vector');
close(fig);

%% -------- Cohort plots (mean ± SEM) --------
paddedYL = @(y) ...
    ( isempty(y(isfinite(y))) * [-1 1] + ...
      ~isempty(y(isfinite(y))) * [ ...
         min(y(isfinite(y))) - 0.05*(max(y(isfinite(y))) - min(y(isfinite(y))) + eps), ...
         max(y(isfinite(y))) + 0.05*(max(y(isfinite(y))) - min(y(isfinite(y))) + eps) ] );

% Define interval to remove BEFORE iso-OFF
crop_start = -14;      % <--- change these to whatever interval you want
crop_end   = -5;

% Mask to REMOVE that specific window
removeMask = ~(tCoh >= crop_start & tCoh <= crop_end);

% Apply removal
tCoh_c       = tCoh(removeMask);
coh_dFF_c     = coh_dFF(removeMask);
coh_dFF_sem_c = coh_dFF_sem(removeMask);
coh_z_c       = coh_z(removeMask);
coh_z_sem_c   = coh_z_sem(removeMask);

% ---- IMPORTANT: define smoothing window (missing in your error) ----
sw = max(1, round(smooth_plot_s / dtMed));

% Smooth
ycoh  = movmean(coh_dFF_c, sw, 'omitnan');
ycohZ = movmean(coh_z_c,   sw, 'omitnan');

%% ---- ΔF/F plot ----
fig = figure('Color','w','Units','pixels','Position',[100 100 FIGW FIGH],'Renderer','painters');
hold on;

allY = [ycoh(:)-coh_dFF_sem_c(:); ycoh(:)+coh_dFF_sem_c(:)];
yl = paddedYL(allY');
ylim(yl);
xlim([tCoh_c(1), tCoh_c(end)]);

% Iso-OFF marker
plot([0 0], yl, '--', 'Color',[0.5 0.5 0.5], 'LineWidth',1.2);

% SEM band
loP = ycoh  - coh_dFF_sem_c;
hiP = ycoh  + coh_dFF_sem_c;
patch([tCoh_c fliplr(tCoh_c)], [loP fliplr(hiP)], shadeCol, 'EdgeColor','none');

% Mean line
plot(tCoh_c, ycoh, 'Color', lineCol, 'LineWidth', 2);

xlabel('Time from iso-OFF (s)');
ylabel('% \DeltaF/F');
title('Awakening cohort – %\DeltaF/F \pm SEM (cropped interval removed)');
grid on; box on;
set(fig,'PaperPositionMode','auto');

savefig(fig, fullfile(out, 'Cohort_fulltrace_dFF_isoOFF.fig'));
exportgraphics(fig, fullfile(out, 'Cohort_fulltrace_dFF_isoOFF.pdf'), 'ContentType','vector');
close(fig);

%% ---- z-score plot ----
fig = figure('Color','w','Units','pixels','Position',[100 100 FIGW FIGH],'Renderer','painters');
hold on;

allYz = [ycohZ(:)-coh_z_sem_c(:); ycohZ(:)+coh_z_sem_c(:)];
ylZ = paddedYL(allYz');
ylim(ylZ);
xlim([tCoh_c(1), tCoh_c(end)]);

plot([0 0], ylZ, '--', 'Color',[0.5 0.5 0.5], 'LineWidth',1.2);

loZP = ycohZ - coh_z_sem_c;
hiZP = ycohZ + coh_z_sem_c;
patch([tCoh_c fliplr(tCoh_c)], [loZP fliplr(hiZP)], shadeCol, 'EdgeColor','none');

plot(tCoh_c, ycohZ, 'Color', lineCol, 'LineWidth', 2);

xlabel('Time from iso-OFF (s)');
ylabel('z-score');
title('Awakening cohort – z \pm SEM (cropped interval removed)');
grid on; box on;
set(fig,'PaperPositionMode','auto');

savefig(fig, fullfile(out, 'Cohort_fulltrace_z_isoOFF.fig'));
exportgraphics(fig, fullfile(out, 'Cohort_fulltrace_z_isoOFF.pdf'), 'ContentType','vector');
close(fig);

disp(['Done. Outputs -> ' out]);

%% ============================================================
%% ============================================================
%  Latency-to-rise per mouse + Pre vs Post comparison (paired)
%  Uses FULL_t_rel + FULL_dFFpct (already stored in your script)

 % Latency-to-rise + Pre/Post + One-mouse diagnostic
% ============================================================

% ---------- SETTINGS (define ONCE) ----------
preWin      = [-10 0];     % baseline window (s) relative to iso-OFF
kThreshSD   = 2;           % threshold = baseline mean + k * baseline SD
hold_s      = 2;           % must stay above threshold this long (s)

postOffset_s = 0;                              % post window starts at latency + offset
preDur_s     = abs(preWin(2) - preWin(1));     % e.g. 10 s
postDur_s    = preDur_s;                       % equal window lengths (fair)

useLatencyAnchoredPost = true;   % keep TRUE for your main analysis, the post is set per mouse based on the signal rising 2 sd above baseline
fixedPostWin = [40 50];          % used only if you set useLatencyAnchoredPost=false for fixed post 

% Choose ONE mouse to inspect
mouse_to_check = 4;  % 1..numel(FULL_t_rel)

% ---------- CONTAINERS ----------
nM = numel(FULL_t_rel);

latency_s      = nan(nM,1);
thr_value      = nan(nM,1);
base_mu        = nan(nM,1);
base_sd        = nan(nM,1);

preMean        = nan(nM,1);
postMean       = nan(nM,1);
deltaPostPre   = nan(nM,1);

postStart_used = nan(nM,1);
postEnd_used   = nan(nM,1);

% ---------- PER-MOUSE: latency + pre/post ----------
for ii = 1:nM
    ti = FULL_t_rel{ii}(:);
    yi = FULL_dFFpct{ii}(:);

    good = isfinite(ti) & isfinite(yi);
    ti = ti(good);
    yi = yi(good);
    if numel(ti) < 10, continue; end

    % Baseline stats
    baseMask = (ti >= preWin(1)) & (ti < preWin(2));
    if nnz(baseMask) < 5, continue; end
    %baseline mean & SD defined in each mouse 
    mu0 = mean(yi(baseMask), 'omitnan');
    sd0 = std(yi(baseMask), 0, 'omitnan');
    sd0 = max(sd0, eps);

    base_mu(ii) = mu0;
    base_sd(ii) = sd0;

    thr = mu0 + kThreshSD * sd0;
    thr_value(ii) = thr;

    % Latency detection: sustained above threshold
    afterMask = (ti >= 0);
    tA = ti(afterMask);
    yA = yi(afterMask);
    if numel(tA) < 5, continue; end

    above = (yA > thr);

    dt = diff(tA);
    dt = dt(isfinite(dt) & dt > 0);
    if isempty(dt), continue; end
    dtMed = median(dt);
    hold_n = max(1, round(hold_s / dtMed));

    lat = NaN;
    runCount = 0;
    for k = 1:numel(above)
        if above(k), runCount = runCount + 1; else, runCount = 0; end
        if runCount >= hold_n
            startIdx = k - hold_n + 1;
            lat = tA(startIdx);
            break
        end
    end
    latency_s(ii) = lat;

    % Pre mean
    preMean(ii) = mean(yi(baseMask), 'omitnan');

    % Post window
    if useLatencyAnchoredPost
        if ~isfinite(lat), continue; end
        postStart = lat + postOffset_s;
        postEnd   = postStart + postDur_s;
    else
        postStart = fixedPostWin(1);
        postEnd   = fixedPostWin(2);
    end

    postMask = (ti >= postStart) & (ti < postEnd);
    if nnz(postMask) < 5, continue; end

    postStart_used(ii) = postStart;
    postEnd_used(ii)   = postEnd;

    postMean(ii)     = mean(yi(postMask), 'omitnan');
    deltaPostPre(ii) = postMean(ii) - preMean(ii);
end

% ---------- VALID MICE ----------
valid = isfinite(preMean) & isfinite(postMean) & isfinite(latency_s);
preV  = preMean(valid);
postV = postMean(valid);
dV    = deltaPostPre(valid);
latV  = latency_s(valid);
thrV  = thr_value(valid);

Nm = numel(preV);

fprintf('\n========== Latency-to-rise + Pre/Post (latency-anchored) ==========\n');
fprintf('N mice (valid): %d\n', Nm);
fprintf('Latency (s): mean ± SEM = %.2f ± %.2f\n', mean(latV), std(latV)/sqrt(max(Nm,1)));
fprintf('Pre  mean ± SEM:  %.4f ± %.4f\n', mean(preV),  std(preV)/sqrt(max(Nm,1)));
fprintf('Post mean ± SEM:  %.4f ± %.4f\n', mean(postV), std(postV)/sqrt(max(Nm,1)));
fprintf('Delta(Post-Pre) ± SEM: %.4f ± %.4f\n', mean(dV), std(dV)/sqrt(max(Nm,1)));

%stats
% ---------- STATISTICS (explicit two-tailed) ----------
alpha = 0.05;
tail_used = 'two-tailed';

if Nm >= 2
    % Paired t-test (two-tailed)
    [~, p_t, ci_t, stats_t] = ttest(postV, preV, ...
        'Alpha', alpha, 'Tail', 'both');

    % Wilcoxon signed-rank (two-tailed)
    try
        p_sr = signrank(postV, preV, ...
            'Alpha', alpha, 'Tail', 'both');
    catch
        p_sr = NaN;
    end

    % Effect size (Cohen's dz for paired data)
    dz = mean(dV) / std(dV);

    fprintf('\n========== Latency-anchored Pre/Post statistics ==========\n');
    fprintf('Test: Paired t-test (%s)\n', tail_used);
    fprintf('N mice: %d\n', Nm);
    fprintf('t(%d) = %.3f, p = %.4g\n', stats_t.df, stats_t.tstat, p_t);
    fprintf('95%% CI of difference: [%.4f, %.4f]\n', ci_t(1), ci_t(2));
    fprintf('Effect size (Cohen''s dz): %.2f\n', dz);
    fprintf('Wilcoxon signed-rank (%s): p = %.4g\n', tail_used, p_sr);
end


% ---------- SAVE CSV ----------
Tlat = table(find(valid), latency_s(valid), thr_value(valid), preMean(valid), postMean(valid), deltaPostPre(valid), ...
    postStart_used(valid), postEnd_used(valid), ...
    'VariableNames', {'mouse_index','latency_s','threshold_dFF','pre_mean_dFF','post_mean_dFF','post_minus_pre_dFF','postStart_s','postEnd_s'});
writetable(Tlat, fullfile(out, 'LatencyAndPrePost_isoOFF_dFF.csv'));
% ---------- SAVE STATS (manuscript-ready) ----------
StatsTable = table( ...
    Nm, ...
    string(tail_used), ...
    mean(preV),  std(preV)/sqrt(Nm), ...
    mean(postV), std(postV)/sqrt(Nm), ...
    mean(dV),    std(dV)/sqrt(Nm), ...
    stats_t.tstat, stats_t.df, p_t, ...
    ci_t(1), ci_t(2), ...
    dz, p_sr, ...
    'VariableNames', { ...
        'N_mice', ...
        'tail', ...
        'pre_mean','pre_SEM', ...
        'post_mean','post_SEM', ...
        'delta_mean','delta_SEM', ...
        't_stat','df','p_ttest', ...
        'CI_low','CI_high', ...
        'cohens_dz','p_signrank' ...
    });

writetable(StatsTable, fullfile(out, 'LatencyAnchored_PrePost_STATS.csv'));

% ---------- PLOT 1: Latency ----------
% ---------- PLOT 1: Latency (improved) ----------
latCol   = lineCol;           % green mean
ptCol    = [0.55 0.55 0.55];  % grey points
bandCol  = [0.80 0.93 0.85];  % your shadeCol (light green)

fig = figure('Color','w','Units','pixels','Position',[260 260 360 300],'Renderer','painters');
hold on;

% Bar (mean)
bar(1, mean(latV), 0.5, 'FaceColor',[0.80 0.93 0.85], 'EdgeColor','none');

% SEM error bar
errorbar(1, mean(latV), std(latV)/sqrt(Nm), ...
    'k', 'LineWidth',1.8, 'CapSize',12);

% Individual mice
jit = 0.08;
scatter(1 + (rand(Nm,1)-0.5)*2*jit, latV, 55, 'filled', ...
    'MarkerFaceColor',[0.55 0.55 0.55], 'MarkerEdgeColor','none');

xlim([0.5 1.5]);
set(gca,'XTick',1,'XTickLabel',{'Latency'});
ylabel('Latency to rise (s)');
title(sprintf('Latency to rise (> %g SD, N=%d)', kThreshSD, Nm));

grid off; box off;
set(gca,'TickDir','out','LineWidth',1);
set(fig,'PaperPositionMode','auto');

savefig(fig, fullfile(out, 'LatencyToRise_bar.fig'));
exportgraphics(fig, fullfile(out, 'LatencyToRise_bar.pdf'), 'ContentType','vector');
close(fig);



% ---------- PLOT 2: Pre vs Post paired ----------
% ---------- PLOT 2: Pre vs Post paired (grey pre, green post) ----------
preCol  = [0.65 0.65 0.65];    % grey
postCol = lineCol;             % green
linkCol = [0.80 0.80 0.80];    % light grey lines

fig = figure('Color','w','Units','pixels','Position',[300 300 460 340],'Renderer','painters');
hold on;

% Connect within-mouse pairs
for k = 1:Nm
    plot([1 2], [preV(k) postV(k)], '-', 'Color', linkCol, 'LineWidth', 1);
end

% Slight horizontal jitter so points don't overlap
jit = 0.06;
xPre  = 1 + (rand(Nm,1)-0.5)*2*jit;
xPost = 2 + (rand(Nm,1)-0.5)*2*jit;

scatter(xPre,  preV,  55, 'filled', 'MarkerFaceColor', preCol,  'MarkerEdgeColor','none');
scatter(xPost, postV, 55, 'filled', 'MarkerFaceColor', postCol, 'MarkerEdgeColor','none');

% Mean ± SEM (black)
errorbar(1, mean(preV),  std(preV)/sqrt(Nm), 'k', 'LineWidth',2,'CapSize',12);
errorbar(2, mean(postV), std(postV)/sqrt(Nm), 'k', 'LineWidth',2,'CapSize',12);

xlim([0.5 2.5]);
set(gca,'XTick',[1 2],'XTickLabel',{'Pre','Post'});
ylabel('% \DeltaF/F (window mean)');
title(sprintf('Pre (%ds) vs Post (%ds) anchored to latency', round(preDur_s), round(postDur_s)));
grid off; box off;

% ---------- Significance bracket + asterisk ----------
% Uses p_t from your paired t-test block above
yMax = max([preV(:); postV(:)]);
yMin = min([preV(:); postV(:)]);
yRange = max(yMax - yMin, eps);

ySig = yMax + 0.18*yRange;       % height of bracket
hSig = 0.04*yRange;              % little vertical ticks

% bracket
plot([1 1 2 2], [ySig-hSig ySig ySig ySig-hSig], 'k', 'LineWidth', 1.5);

% choose label
if exist('p_t','var') ~= 1 || ~isfinite(p_t)
    sigText = '';
elseif p_t < 0.001
    sigText = '***';
elseif p_t < 0.01
    sigText = '**';
elseif p_t < 0.05
    sigText = '*';
else
    sigText = 'n.s.';
end

text(1.5, ySig + 0.03*yRange, sigText, ...
    'HorizontalAlignment','center', 'FontSize', 16, 'FontWeight','bold');

% make sure y-limits include the annotation
ylim([yMin - 0.05*yRange, ySig + 0.12*yRange]);

set(fig,'PaperPositionMode','auto');

savefig(fig, fullfile(out, 'PrePost_paired_latencyAnchored.fig'));
exportgraphics(fig, fullfile(out, 'PrePost_paired_latencyAnchored.pdf'), 'ContentType','vector');
close(fig);


%% ---------- DIAGNOSTIC: SAVE ALL MICE ----------
for mouse_to_check = 1:nM

    ti = FULL_t_rel{mouse_to_check}(:);
    yi = FULL_dFFpct{mouse_to_check}(:);

    good = isfinite(ti) & isfinite(yi);
    ti = ti(good); yi = yi(good);

    if numel(ti) < 10
        continue
    end

    baseMask = (ti >= preWin(1)) & (ti < preWin(2));
    if nnz(baseMask) < 5
        continue
    end

    mu0 = mean(yi(baseMask), 'omitnan');
    sd0 = max(std(yi(baseMask), 0, 'omitnan'), eps);
    thr = mu0 + kThreshSD * sd0;

    % --- latency detection (same as your main code: sustained above thr) ---
    afterMask = (ti >= 0);
    tA = ti(afterMask); yA = yi(afterMask);
    if numel(tA) < 5
        continue
    end

    above = (yA > thr);

    dt = diff(tA);
    dt = dt(isfinite(dt) & dt > 0);
    if isempty(dt)
        continue
    end
    dtMed = median(dt);
    hold_n = max(1, round(hold_s / dtMed));

    lat = NaN;
    runCount = 0;
    for k = 1:numel(above)
        if above(k), runCount = runCount + 1; else, runCount = 0; end
        if runCount >= hold_n
            lat = tA(k-hold_n+1);
            break
        end
    end

    postStart = lat + postOffset_s;
    postEnd   = postStart + postDur_s;

    % --- Plot ---
    fig = figure('Color','w','Units','pixels','Position',[200 200 1000 360],'Renderer','painters');
    hold on;

    % smoothing for display only
    dtAll = diff(ti);
    dtAll = dtAll(isfinite(dtAll) & dtAll > 0);
    dtAll = median(dtAll);
    sw = max(1, round(2 / dtAll));
    yPlot = movmean(yi, sw, 'omitnan');

    yl = [min(yPlot,[],'omitnan') max(yPlot,[],'omitnan')];
    if ~all(isfinite(yl)) || yl(1)==yl(2), yl = [-1 1]; end
    pad = 0.06*(yl(2)-yl(1)+eps);
    yl = [yl(1)-pad yl(2)+pad];

    % baseline shading
    patch([preWin(1) preWin(2) preWin(2) preWin(1)], [yl(1) yl(1) yl(2) yl(2)], ...
          [0.92 0.92 0.92], 'EdgeColor','none', 'FaceAlpha',0.4);

    % post window shading + latency marker
    if isfinite(lat)
        patch([postStart postEnd postEnd postStart], [yl(1) yl(1) yl(2) yl(2)], ...
              [0.80 0.93 0.85], 'EdgeColor','none', 'FaceAlpha',0.35);
        plot([lat lat], yl, '-', 'Color',[0.12 0.60 0.24], 'LineWidth',2);
        text(lat, yl(2), sprintf('  latency=%.2fs', lat), 'VerticalAlignment','top', ...
            'Color',[0.12 0.60 0.24], 'FontWeight','bold');
    end

    % iso-OFF marker and threshold line
    plot([0 0], yl, '--', 'Color',[0.4 0.4 0.4], 'LineWidth',1.4);
    yline(thr, ':', sprintf('thr = %.3f (mu+%gSD)', thr, kThreshSD), ...
        'Color',[0.55 0.2 0.2], 'LineWidth',1.5);

    % trace
    plot(ti, yPlot, 'k', 'LineWidth', 1.6);

    xlim([min(ti) max(ti)]);
    ylim(yl);
    xlabel('Time from iso-OFF (s)');
    ylabel('% \DeltaF/F');
    title(sprintf('Diagnostic window check (mouse #%d)', mouse_to_check));
    grid on; box on;

    set(fig,'PaperPositionMode','auto');

    % --- Save unique filenames for each mouse ---
    savefig(fig, fullfile(out, sprintf('DIAG_mouse%02d_latency_windows.fig', mouse_to_check)));
    exportgraphics(fig, fullfile(out, sprintf('DIAG_mouse%02d_latency_windows.pdf', mouse_to_check)), 'ContentType','vector');

    close(fig);
end

disp('All diagnostic plots saved (one per mouse).');
