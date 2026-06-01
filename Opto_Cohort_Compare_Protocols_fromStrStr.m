% % Script used for nLightGh Project-optogenetic data 

%% 0) RESET & FOLDER SELECTION
clear; clc;
% Force MATLAB to use built-in tiledlayout, not custom shadowed version
bad_tiledlayout_path = 'K:\ZACH\Data analysis\Matlab Functions\aosses-tue-fastACI-2a9b49b\Plotting\tiledlayout_forward';
if contains(path, bad_tiledlayout_path)
    rmpath(bad_tiledlayout_path);
    rehash;
    clear functions;
end
% ===== HOW TO SELECT FOLDERS =====
% When running Section 0:
%
% 1) Enter:
%    N = 1
%
% 2) When asked "Search within subfolders (recursive)?"
%    Click: YES
%
% 3) In the folder selection window, choose this parent folder:
%    K:\ZACH\In vivo\nLightGh Project\Optogenetics_terminals\Data for averaging cohorts\nLightG2b vs nLightG
%
% This will automatically load ALL .mat files from all protocol subfolders
% (e.g., 5Hz, 20Hz, different durations, all mice).
%
% NOTE:
% Only files matching:
%    nLightG2b_*Hz_*sec_*.mat
% will be included. Other files will be ignored.
% --- Choose how many root folders to include ---
N = input('How many folders do you want to include? ');
if isempty(N) || ~isscalar(N) || N < 1 || ~isfinite(N)
    error('Please enter a positive integer.');
end
N = floor(N);

recurseAns = questdlg('Search within subfolders (recursive)?', ...
                      'Recursive search', 'Yes','No','Yes');
recurse = strcmpi(recurseAns,'Yes');

roots = strings(0,1);
for k = 1:N
    r = uigetdir('', sprintf('Select folder %d of %d', k, N));
    if isequal(r,0), error('Selection canceled.'); end
    roots(end+1,1) = string(r);
end

% --- Find files once; you can re-run later sections without reselecting ---
pat = 'nLightG2b_*Hz_*sec_*.mat';
files = struct('folder',{},'name',{},'date',{},'bytes',{},'isdir',{},'datenum',{});
for k = 1:numel(roots)
    if recurse
        fk = dir(fullfile(roots(k), '**', pat));  % recursive
    else
        fk = dir(fullfile(roots(k), pat));        % single folder
    end
    files = [files; fk(:)]; %#ok<AGROW>
end

% De-duplicate by full path
if ~isempty(files)
    fullpaths = cellfun(@(f,p) fullfile(f,p), {files.folder}', {files.name}', 'uni', 0);
    [~, ia] = unique(fullpaths, 'stable');
    files = files(ia);
end

if isempty(files)
    error('No files matching "%s" found in the selected folder(s).', pat);
end
fprintf('Selected %d folder(s). Found %d MAT files total.\n', numel(roots), numel(files));

% Output folder
out = fullfile(roots(1), 'Opto_Compare_Protocols_v2_270326');
if ~isfolder(out), mkdir(out); end


%% 1) PARAMETERS (edit and re-run this section anytime)
% Trial window for trial-aligned plots
pre_event_s   = 5; %10
post_event_s  = 35; %40

% --- Stim cap settings ---
N_STIM_KEEP = 3;          % keep first N stim (some recordings in awake, 5Hz had 5 stim)
CAP_HZ      = 5;          % ONLY 5 Hz
CAP_STATE   = "awake";    % ONLY awake


% Filtering & smoothing
lp_Hz         = 3;
smooth_plot_s = 0.75;    % for display only (full-trace & cohort full-trace)
targetFsTrial = [];      % [] -> first file’s Fs (rounded); else numeric
z_base_s      = 120;     % baseline window for full-trace z

% --- Per-event denominator choice for dFF (boost control) --- if scalar f0
% (one number)
% 
dff_den_mode  = 'fit_mean';   % 'fit_mean' | 'fit_median' | 'fit_early_mean' | 'fit_mean_minus_k_sd' | 'raw_mean' | 'scale'
dff_k_sd      = 0.5;          % used when dff_den_mode = 'fit_mean_minus_k_sd'
dff_scale     = 0.95;         % used when dff_den_mode = 'scale' (e.g., 0.95 -> 5% boost)
dff_min_floor = eps;          % safety to avoid 0/neg denominators

% Plotting appearance
MAXPLOTPTS    = 20000;
FIGW = 950; FIGH = 360;
shadeCol      = [0.90 0.95 1.00];
eventCol_full = [0.90 0.95 1.00];
lineCol_full  = [0.12 0.60 0.24];
make_figs     = true;    % set false if you don’t want per-mouse full-trace figures

% (re)initialize protocol table and trial timebase if you want to start over
% protoTable = table('Size',[0 4], 'VariableTypes',{'string','double','double','string'}, ...
%                    'VariableNames',{'key','Hz','Dur','State'});
% TRIAL_t = [];


%% 2) INIT/RESET CONTAINERS (safe to re-run if you want to start fresh)
% If these exist and you want to append, comment this block out.
Klist           = string.empty(0,1);
KEY_MAVG_dFF    = containers.Map('KeyType','char','ValueType','any');
KEY_MSEM_dFF    = containers.Map('KeyType','char','ValueType','any');
KEY_MAVG_z      = containers.Map('KeyType','char','ValueType','any');
KEY_MSEM_z      = containers.Map('KeyType','char','ValueType','any');
KEY_TRIALS_dFF  = containers.Map('KeyType','char','ValueType','any');
KEY_TRIALS_z    = containers.Map('KeyType','char','ValueType','any');
KEY_PULSES_S    = containers.Map('KeyType','char','ValueType','any'); % optional
KEY_FULL_t      = containers.Map('KeyType','char','ValueType','any'); % full traces
KEY_FULL_dFF    = containers.Map('KeyType','char','ValueType','any');
KEY_FULL_z      = containers.Map('KeyType','char','ValueType','any');
KEY_EVT_T       = containers.Map('KeyType','char','ValueType','any');

protoTable = table('Size',[0 4], ...
    'VariableTypes',{'string','double','double','string'}, ...
    'VariableNames',{'key','Hz','Dur','State'});

TRIAL_t = [];  % common trial grid will be built from first file/duration


%% 3) PER-FILE PROCESSING (final; raw TTL pulses -> train starts; masked robust fit)
for i = 1:numel(files)
    fpath = fullfile(files(i).folder, files(i).name);

    % ---- Parse name: nLightG2b_<mouse>_<Hz>Hz_<Dur>sec_<state>_... ----
    [~, base, ~] = fileparts(fpath);
    tokens = regexp(base, 'nLightG2b_(?<mouse>[^_]+)_(?<Hz>\d+)Hz_(?<Dur>\d+)sec_(?<state>awake|anaesthesia)', ...
                    'names', 'once');
    if isempty(tokens)
        fprintf('Skipping (name parse failed): %s\n', files(i).name);
        continue;
    end
    Hz    = str2double(tokens.Hz);
    Dur   = str2double(tokens.Dur);
    state = string(tokens.state);

    % ---- Load file ----
    S = load(fpath);
    if ~isfield(S,'StrStr'), fprintf('Skipping (no StrStr): %s\n', files(i).name); continue; end
    fn = fieldnames(S.StrStr);
    if numel(fn) ~= 1, fprintf('Skipping (weird StrStr): %s\n', files(i).name); continue; end
    F = S.StrStr.(fn{1});
    mname = fn{1};

    % ---- Time & channels ----
    if ~isfield(F,'x'), fprintf('Skipping (no time x): %s\n', files(i).name); continue; end
    t = F.x(:);
    if     isfield(F,'FunctionalSignal_demodulated_Clean_filtered'), f465 = F.FunctionalSignal_demodulated_Clean_filtered(:);
    elseif isfield(F,'FunctionalSignal_demodulated_Clean'),          f465 = F.FunctionalSignal_demodulated_Clean(:);
    elseif isfield(F,'FunctionalSignal_demodulated'),                f465 = F.FunctionalSignal_demodulated(:);
    else,  fprintf('Skipping (no 465): %s\n', files(i).name); continue;
    end
    if     isfield(F,'IsosbesticSignal_demodulated_Clean_filtered'), f405 = F.IsosbesticSignal_demodulated_Clean_filtered(:);
    elseif isfield(F,'IsosbesticSignal_demodulated_Clean'),          f405 = F.IsosbesticSignal_demodulated_Clean(:);
    elseif isfield(F,'IsosbesticSignal_demodulated'),                f405 = F.IsosbesticSignal_demodulated(:);
    else,  fprintf('Skipping (no 405): %s\n', files(i).name); continue;
    end

    % Prefer Fs from the file (FpS); fall back to t-based estimate if missing
    % if isfield(F,'FpS') && isfinite(double(F.FpS)) && double(F.FpS)>0
    %     Fs = double(F.FpS);
    % else
    %     dt = diff(t); dt = dt(dt>0 & isfinite(dt));
    %     if isempty(dt), fprintf('Skipping (bad time): %s\n', files(i).name); continue; end
    %     Fs = 1/median(dt);
    % end


    % Trim to common length
    L = min([numel(t), numel(f465), numel(f405)]);
    t = t(1:L); f465 = f465(1:L); f405 = f405(1:L);

    % Fs
    dt = diff(t); dt = dt(dt>0 & isfinite(dt));
    if isempty(dt), fprintf('Skipping (bad time): %s\n', files(i).name); continue; end
    Fs = 1/median(dt);


    % ---- (A) RAW TTL PULSES -> TRAIN STARTS (evt_t) ----
    % 1) Prefer per-pulse index arrays (e.g., index_TTL_start), convert via t
    pulse_index_candidates = { ...
        'index_TTL_start','Index_TTL_start','Index_TTL_Start', ...
        'TTL_start_index','TTL_Start_Index','TTL_Start_Indices', ...
        'index_TTL','TTL_Index','TTL_Pulse_Index'};
    t_pulse_s = [];
    for c = 1:numel(pulse_index_candidates)
        if isfield(F, pulse_index_candidates{c})
            idxTTL = double(F.(pulse_index_candidates{c})(:));
            idxTTL = idxTTL(isfinite(idxTTL));
            if ~isempty(idxTTL)
                idxTTL(idxTTL<1) = 1; idxTTL(idxTTL>numel(t)) = numel(t);
                t_pulse_s = t(idxTTL);
                break
            end
        end
    end
    % 2) If not found, fall back to per-pulse times
    if isempty(t_pulse_s)
        pulse_time_candidates = {'Stim_Pulse_Times','PulseTimes','TTL_Times'};
        for c = 1:numel(pulse_time_candidates)
            if isfield(F, pulse_time_candidates{c})
                tt = double(F.(pulse_time_candidates{c})(:));
                tt = tt(isfinite(tt));
                if ~isempty(tt)
                    maxp = max(tt);
                    if maxp <= t(end)*1.5
                        t_pulse_s = tt;                     % seconds
                    elseif maxp > 1e4 && isfinite(Fs)
                        t_pulse_s = tt / Fs;                % samples -> sec
                    elseif maxp > 1000 && t(end) < 1000
                        t_pulse_s = tt / 1000;              % ms -> sec
                    else
                        dd = diff(tt); dd = dd(isfinite(dd) & dd>0);
                        if ~isempty(dd) && abs(median(dd) - 1) < 0.1 && isfinite(Fs)
                            t_pulse_s = tt / Fs;            % samples
                        else
                            t_pulse_s = tt;                 % assume sec
                        end
                    end
                end
                break
            end
        end
    end
    % keep pulses in-bounds
    if ~isempty(t_pulse_s)
        t_pulse_s = t_pulse_s(:)'; 
        t_pulse_s = t_pulse_s(isfinite(t_pulse_s) & t_pulse_s>=t(1) & t_pulse_s<=t(end));
    end

    % 3) Segment pulses into trains by a robust gap threshold; first pulse of each train = start
    evt_t = [];
    if ~isempty(t_pulse_s)
        per     = 1/max(Hz, eps);      % pulse period (s)
        ipi     = diff(t_pulse_s);     % inter-pulse interval (s)
        gap_thr = max(Dur - 1.0, 4*per); % > within-train, < ITI
        is_start  = [true, ipi > gap_thr];
        evt_t = t_pulse_s(is_start);
        evt_t = unique(evt_t(isfinite(evt_t)), 'stable');
    end

    % ---- (B) LOW-PASS + MASKED ROBUST FIT ----
    % Low-pass
    try
        [b,a] = butter(3, lp_Hz/(Fs/2), 'low');
        x465 = filtfilt(b,a,f465);
        x405 = filtfilt(b,a,f405);
    catch
        win = max(3, round(Fs/lp_Hz));
        x465 = movmean(f465, win, 'omitnan');
        x405 = movmean(f405, win, 'omitnan');
    end

    % Build fit mask excluding windows around each train start
    fit_mask = isfinite(t) & isfinite(x405) & isfinite(x465);
    if ~isempty(evt_t)
        pre_excl  = 2;              % seconds before start
        post_excl = Dur + 8;        % seconds after start
        for s0 = evt_t(:)'
            fit_mask = fit_mask & ~(t >= (s0 - pre_excl) & t <= (s0 + post_excl));
        end
    end
    if nnz(fit_mask) < max(200, round(0.2*numel(t)))
        fit_mask = isfinite(x405) & isfinite(x465);  % fallback
    end

    % 405→465 robust fit on masked points; fallback to polyfit
    sWarn = warning('query','stats:statrobustfit:IterationLimit');
    warning('error','stats:statrobustfit:IterationLimit');
    try
        p = robustfit(x405(fit_mask), x465(fit_mask));  % p(1)=intercept, p(2)=slope
        Ffit = p(1) + p(2)*x405;                        % apply to full trace
    catch
        p    = polyfit(x405(fit_mask), x465(fit_mask), 1);
        Ffit = polyval(p, x405);
    end
    try
        warning(sWarn.state, 'stats:statrobustfit:IterationLimit');
    catch
        warning('off','stats:statrobustfit:IterationLimit');
    end

    Ffit    = max(Ffit, prctile(Ffit(fit_mask),1));    % floor
    dFF_pct = 100 * (x465 - Ffit) ./ Ffit;

    % ---- Full-trace z (first z_base_s seconds) ----
    base_mask = (t >= 0) & (t < z_base_s);
    if nnz(base_mask) < round(Fs*10)
        base_mask = t < min(z_base_s, t(1)+60);
    end
    mu0 = mean(dFF_pct(base_mask), 'omitnan');
    sd0 = std(dFF_pct(base_mask), 0, 'omitnan'); sd0 = max(sd0, eps);
    z_full = (dFF_pct - mu0) / sd0;

    % ---- (C) Key bookkeeping (define key/ck BEFORE writing to maps) ----
    key = sprintf('%02dHz_%02ds_%s', Hz, Dur, state);
    if ~any(Klist == key)
        Klist(end+1,1) = string(key);    %#ok<AGROW>
        protoTable = [protoTable; {string(key), Hz, Dur, state}]; %#ok<AGROW>
    end
    ck = char(key);

    % Save raw TTL pulses (optional)
    if ~isempty(t_pulse_s)
        if isKey(KEY_PULSES_S, ck), P = KEY_PULSES_S(ck); else, P = {}; end
        P{end+1} = t_pulse_s(:);
        KEY_PULSES_S(ck) = P;
        try
            mslug = regexprep(mname, '[^\w\-]+', '_');
            writematrix(t_pulse_s(:), fullfile(out, sprintf('%s_%s_TTLpulses_sec.csv', mslug, ck)));
        catch
        end
    end

    % ---- Cap ONLY for 5 Hz / awake ----
    evt_t_use = evt_t(:);
    if strcmpi(state, CAP_STATE) && Hz==CAP_HZ && numel(evt_t_use) > N_STIM_KEEP
        evt_t_use = evt_t_use(1:N_STIM_KEEP);
    end
    evt_t = evt_t_use;  % overwrite with kept list

    % ---- Store FULL traces & (kept) event times ----
    if isKey(KEY_FULL_t, ck), Tcell = KEY_FULL_t(ck); else, Tcell = {}; end
    if isKey(KEY_FULL_dFF, ck), Dcell = KEY_FULL_dFF(ck); else, Dcell = {}; end
    if isKey(KEY_FULL_z, ck), Zcell = KEY_FULL_z(ck); else, Zcell = {}; end
    if isKey(KEY_EVT_T, ck), Ecell = KEY_EVT_T(ck); else, Ecell = {}; end
    Tcell{end+1} = t(:);        KEY_FULL_t(ck)   = Tcell;
    Dcell{end+1} = dFF_pct(:);  KEY_FULL_dFF(ck) = Dcell;
    Zcell{end+1} = z_full(:);   KEY_FULL_z(ck)   = Zcell;
    Ecell{end+1} = evt_t(:);    KEY_EVT_T(ck)    = Ecell;

     % ---- Build / extend common TRIAL_t ----
    if isempty(TRIAL_t)
        Fs_comm = round(Fs);
        if ~isempty(targetFsTrial) && isnumeric(targetFsTrial), Fs_comm = targetFsTrial; end
        totT = pre_event_s + Dur + post_event_s;
        Nt   = max(2, round(totT * Fs_comm) + 1);
        TRIAL_t = linspace(-pre_event_s, Dur + post_event_s, Nt);
    else
        neededEnd = Dur + post_event_s;
        if neededEnd > TRIAL_t(end) + 1e-9
            Fs_comm = (numel(TRIAL_t)-1) / (TRIAL_t(end) - TRIAL_t(1));
            newNt   = round((neededEnd - TRIAL_t(1)) * Fs_comm) + 1;
            TRIAL_t = linspace(TRIAL_t(1), neededEnd, newNt);
        end
    end

    % ---- Trial-aligned matrices (from evt_t) ----
    if isempty(evt_t)
        trials_dFF = nan(0, numel(TRIAL_t));
        trials_z   = nan(0, numel(TRIAL_t));
        idx0_all   = [];  %#ok<NASGU>
    else
        idx0_all = round(interp1(t, 1:numel(t), evt_t, 'nearest', 'extrap'));
        idx0_all(idx0_all<1) = 1; idx0_all(idx0_all>L) = L;

        trials_dFF = nan(numel(idx0_all), numel(TRIAL_t));
        trials_z   = nan(numel(idx0_all), numel(TRIAL_t));
        for e = 1:numel(idx0_all)
            idx0 = idx0_all(e);
            i1 = max(1, round(idx0 - pre_event_s*Fs));
            i2 = min(L, round(idx0 + (Dur+post_event_s)*Fs));
            idx = i1:i2;
            rel_t = (idx - idx0)/Fs;

            y = dFF_pct(idx);
            pmask = (rel_t >= -pre_event_s) & (rel_t < 0);
            if nnz(isfinite(y(pmask))) < 5, continue; end
            mu = mean(y(pmask), 'omitnan');
            sd = std(y(pmask)), 0, 'omitnan'; sd = max(sd, eps);

            y0 = y - mu;          % baseline to zero
            zt = (y - mu)/sd;     % per-trial z

            I = TRIAL_t >= rel_t(1) & TRIAL_t <= rel_t(end);
            trials_dFF(e, :) = NaN; 
            trials_z(e, :)   = NaN;
            trials_dFF(e, I) = interp1(rel_t, y0, TRIAL_t(I), 'nearest');
            trials_z(e, I)   = interp1(rel_t, zt, TRIAL_t(I), 'nearest');

        end
    end
               % % scalar F0 from PRE-EVENT fitted baseline
               %  F0 = median(Y_fit(pmask), 'omitnan');          % or: mean(...)
               %  if ~isfinite(F0) || F0 <= 0, F0 = eps; end
               % 
               %  dFF_evt = 100 * (num / F0);    % one number per event, no time-varying denom
    % % ---- Choose a per-event scalar (one number per event not time varying baseline F0 (smaller boosts amp)
    % % ----change in parametersidx0_all = round( 1 + (evt_t - t(1)) * Fs
    %             switch lower(dff_den_mode)
    %                 case 'fit_mean'
    %                     F0 = mean(Y_fit(pmask), 'omitnan');
    % 
    %                 case 'fit_median'          % robust & often slightly smaller than mean
    %                     F0 = median(Y_fit(pmask), 'omitnan');
    % 
    %                 case 'fit_early_mean'      % use earlier part of baseline (less drift)
    %                     early = pmask & (rel_t < -0.5*pre_event_s);
    %                     if nnz(early) < 3, early = pmask; end
    %                     F0 = mean(Y_fit(early), 'omitnan');
    % 
    %                 case 'fit_mean_minus_k_sd' % deliberately smaller: mean − k·SD
    %                     muF = mean(Y_fit(pmask), 'omitnan');
    %                     sdF = std (Y_fit(pmask), 0, 'omitnan');
    %                     F0  = muF - dff_k_sd*sdF;
    % 
    %                 case 'raw_mean'            % baseline from raw 465 instead of fit
    %                     F0 = mean(Y(pmask), 'omitnan');
    % 
    %                 case 'scale'               % shrink the fit mean by a factor (<1 boosts)
    %                     F0 = dff_scale * mean(Y_fit(pmask), 'omitnan');
    % 
    %                 otherwise
    %                     F0 = mean(Y_fit(pmask), 'omitnan');
    %             end
    %             if ~isfinite(F0) || F0 <= 0, F0 = dff_min_floor; end
    % 
    %             % Per-event dF/F using scalar baseline (boosts amplitude vs time-varying denom)
    %             dFF_evt = 100 * (num ./ F0);
    % 
                % Baseline and z on pre-event portion (unchanged)
    %             mu = mean(dFF_evt(pmask), 'omitnan');
    %             sd = std (dFF_evt(pmask), 0, 'omitnan');  sd = max(sd, eps);
    %             y0 = dFF_evt - mu;
    %             zt = (dFF_evt - mu) / sd;
    % 
    %         else
    %             % Fallback: use global dFF on this window, baseline from pre-event
    %             dFF_evt = dFF_pct(idx);                  dFF_evt = dFF_evt(:);
    %             pmY = (rel_t >= -pre_event_s) & (rel_t < 0) & isfinite(dFF_evt);
    %             if nnz(pmY) < 2, continue; end
    %             mu = mean(dFF_evt(pmY), 'omitnan');
    %             sd = std(dFF_evt(pmY), 0, 'omitnan');    sd = max(sd, eps);
    %             y0 = dFF_evt - mu;
    %             zt = (dFF_evt - mu) / sd;
    %         end
    % 
    %         % Re-grid onto the common TRIAL_t
    %         I = (TRIAL_t >= rel_t(1)) & (TRIAL_t <= rel_t(end));
    %         [rel_u, iu] = unique(rel_t);
    %         trials_dFF(e, :) = NaN; 
    %         trials_z  (e, :) = NaN;
    %         trials_dFF(e, I) = interp1(rel_u, y0(iu), TRIAL_t(I), 'nearest');   % no 'extrap'
    %         trials_z  (e, I) = interp1(rel_u, zt(iu),  TRIAL_t(I), 'nearest');   % no 'extrap'
    % 
    %     end
    % end

    % ---- Per-mouse mean ± SEM (trial-aligned) ----
    m_dFF = mean(trials_dFF, 1, 'omitnan');
    m_z   = mean(trials_z,   1, 'omitnan');
    ne_d  = sum(isfinite(trials_dFF), 1);
    ne_z  = sum(isfinite(trials_z),   1);
    s_dFF = std(trials_dFF, 1, 1, 'omitnan') ./ sqrt(max(ne_d,1));
    s_z   = std(trials_z,   1, 1, 'omitnan') ./ sqrt(max(ne_z,1));

    % ---- Append to maps ----
    if isKey(KEY_MAVG_dFF, ck), MavgD = KEY_MAVG_dFF(ck); else, MavgD = {}; end
    if isKey(KEY_MSEM_dFF, ck), MsemD = KEY_MSEM_dFF(ck); else, MsemD = {}; end
    if isKey(KEY_MAVG_z,   ck), MavgZ = KEY_MAVG_z(ck);   else, MavgZ = {}; end
    if isKey(KEY_MSEM_z,   ck), MsemZ = KEY_MSEM_z(ck);   else, MsemZ = {}; end
    MavgD{end+1} = m_dFF; KEY_MAVG_dFF(ck) = MavgD;
    MsemD{end+1} = s_dFF; KEY_MSEM_dFF(ck) = MsemD;
    MavgZ{end+1} = m_z;   KEY_MAVG_z(ck)   = MavgZ;
    MsemZ{end+1} = s_z;   KEY_MSEM_z(ck)   = MsemZ;

    if isKey(KEY_TRIALS_dFF, ck), TrD = KEY_TRIALS_dFF(ck); else, TrD = {}; end
    if isKey(KEY_TRIALS_z,   ck), TrZ = KEY_TRIALS_z(ck);   else, TrZ = {}; end
    TrD{end+1} = trials_dFF; KEY_TRIALS_dFF(ck) = TrD;
    TrZ{end+1} = trials_z;   KEY_TRIALS_z(ck)   = TrZ;

    % ---- Per-mouse CSVs (trial-aligned) ----
    mslug = regexprep(mname, '[^\w\-]+', '_');
    Ttbl  = table(TRIAL_t(:), m_dFF(:), s_dFF(:), m_z(:), s_z(:), ...
                  'VariableNames',{'time_s','dFF_mean_pct','dFF_sem_pct','z_mean','z_sem'});
    writetable(Ttbl, fullfile(out, sprintf('%s_%s_events_avg.csv', mslug, ck)));

    % ---- Optional per-mouse full-trace figures with stim windows ----
    if make_figs && ~isempty(evt_t)
        [~, baseNoExt, ~] = fileparts(fpath);
        baseSlug = regexprep(baseNoExt, '[^\w\-]+', '_');

        % Decimate + smooth (full traces)
        nPlot = numel(t);
        if nPlot > MAXPLOTPTS, idxPlot = round(linspace(1,nPlot,MAXPLOTPTS)); else, idxPlot = 1:nPlot; end
        ksm   = max(1, round(smooth_plot_s * Fs));
        dFF_s = movmean(dFF_pct, ksm, 'omitnan');
        z_s   = movmean(z_full,  ksm, 'omitnan');
        tP  = t(idxPlot); dP = dFF_s(idxPlot); zP = z_s(idxPlot);

        % y-lims helper
        yvec = @(y) y(isfinite(y));
        padYL = @(y) (isempty(yvec(y)))*[-1 1] + (~isempty(yvec(y))) * ...
                     [ min(yvec(y)) - 0.05*(range(yvec(y))+eps), ...
                       max(yvec(y)) + 0.05*(range(yvec(y))+eps) ];

        % dFF full trace
        yl = padYL(dP);
        fig = figure('Color','w','Units','pixels','Position',[80 80 950 320],'Renderer','painters'); hold on
        ylim(yl); xlim([tP(1), tP(end)]);
        for e = 1:numel(evt_t)
            x0 = evt_t(e); x1 = x0 + Dur;
            patch([x0 x1 x1 x0], [yl(1) yl(1) yl(2) yl(2)], eventCol_full, 'EdgeColor','none','FaceAlpha',1);
        end
        plot(tP, dP, 'Color', lineCol_full, 'LineWidth', 1.8);
        xlabel('Time (s)'); ylabel('% \DeltaF/F'); grid on; box on
        title(sprintf('%s — full trace (%%\\DeltaF/F)  [%d Hz, %d s, %s]', mname, Hz, Dur, state), 'Interpreter','none');
        savefig(fig, fullfile(out, sprintf('%s__%s_fulltrace_dFF.fig', baseSlug, ck)));
        exportgraphics(fig, fullfile(out, sprintf('%s__%s_fulltrace_dFF.pdf', baseSlug, ck)), 'ContentType','vector');
        close(fig);

        % z full trace
        yl = padYL(zP);
        fig = figure('Color','w','Units','pixels','Position',[80 80 950 320],'Renderer','painters'); hold on
        ylim(yl); xlim([tP(1), tP(end)]);
        for e = 1:numel(evt_t)
            x0 = evt_t(e); x1 = x0 + Dur;
            patch([x0 x1 x1 x0], [yl(1) yl(1) yl(2) yl(2)], eventCol_full, 'EdgeColor','none','FaceAlpha',1);
        end
        plot(tP, zP, 'Color', lineCol_full, 'LineWidth', 1.8);
        xlabel('Time (s)'); ylabel('z-score'); grid on; box on
        title(sprintf('%s — full trace (z)  [%d Hz, %d s, %s]', mname, Hz, Dur, state), 'Interpreter','none');
        savefig(fig, fullfile(out, sprintf('%s__%s_fulltrace_z.fig', baseSlug, ck)));
        exportgraphics(fig, fullfile(out, sprintf('%s__%s_fulltrace_z.pdf', baseSlug, ck)), 'ContentType','vector');
        close(fig);
    end
end
disp('Per-file processing: DONE.');


%% 4) BUILD COHORT CURVES (TRIAL-ALIGNED) (re-run after changing inclusion)
if isempty(Klist), error('No protocol/state keys collected.'); end

KEY_COH_dFF = containers.Map('KeyType','char','ValueType','any');
KEY_COH_z   = containers.Map('KeyType','char','ValueType','any');

for k = 1:numel(Klist)
    ck = char(Klist(k));
    if ~isKey(KEY_MAVG_dFF, ck) || ~isKey(KEY_MAVG_z, ck), continue; end

    mDs = KEY_MAVG_dFF(ck);   % cell of per-mouse vectors
    mZs = KEY_MAVG_z(ck);
    if isempty(mDs) && isempty(mZs), continue; end

    nM = max(numel(mDs), numel(mZs));
    Dstack = nan(nM, numel(TRIAL_t));
    Zstack = nan(nM, numel(TRIAL_t));
    for m = 1:nM
        if m <= numel(mDs) && ~isempty(mDs{m})
            nk = min(numel(mDs{m}), numel(TRIAL_t));
            Dstack(m,1:nk) = mDs{m}(1:nk);
        end
        if m <= numel(mZs) && ~isempty(mZs{m})
            nk = min(numel(mZs{m}), numel(TRIAL_t));
            Zstack(m,1:nk) = mZs{m}(1:nk);
        end
    end

    nnD = sum(isfinite(Dstack),1);
    nnZ = sum(isfinite(Zstack),1);

    dM  = mean(Dstack,1,'omitnan');
    dSE = std(Dstack,1,1,'omitnan') ./ sqrt(max(nnD,1));
    zM  = mean(Zstack,1,'omitnan');
    zSE = std(Zstack,1,1,'omitnan') ./ sqrt(max(nnZ,1));

    KEY_COH_dFF(ck) = struct('mean',dM,'sem',dSE,'n',nnD);
    KEY_COH_z(ck)   = struct('mean',zM,'sem',zSE,'n',nnZ);

    % Save CSVs
    writetable(table(TRIAL_t(:), dM(:), dSE(:), nnD(:), ...
        'VariableNames',{'time_s','dFF_mean_pct','dFF_sem_pct','n'}), ...
        fullfile(out, sprintf('cohort_%s_dFF.csv', ck)));

    writetable(table(TRIAL_t(:), zM(:), zSE(:), nnZ(:), ...
        'VariableNames',{'time_s','z_mean','z_sem','n'}), ...
        fullfile(out, sprintf('cohort_%s_z.csv', ck)));
end
disp('Cohort trial-aligned curves: DONE.');


%% 5) AVERAGE FULL TRACES PER PROTOCOL×STATE (across mice)
% Uses KEY_FULL_* maps (time-aligned by interpolation on common overlap)
for ik = 1:numel(Klist)
    ck = char(Klist(ik));
    if ~isKey(KEY_FULL_t, ck) || ~isKey(KEY_FULL_dFF, ck) || ~isKey(KEY_FULL_z, ck), continue; end
    Tcells = KEY_FULL_t(ck);
    Dcells = KEY_FULL_dFF(ck);
    Zcells = KEY_FULL_z(ck);
    Ecells = {}; if isKey(KEY_EVT_T, ck), Ecells = KEY_EVT_T(ck); end

    tok = regexp(ck, '(?<Hz>\d+)Hz_(?<Dur>\d+)s_(?<state>\w+)', 'names', 'once');
    Dur = str2double(tok.Dur);
    protoLabel = sprintf('%s Hz × %s s', tok.Hz, tok.Dur);
    stateStr   = tok.state;

    % Build common cohort timebase (overlap; dt = median of medians)
    t_starts = []; t_ends = []; dts = [];
    for i = 1:numel(Tcells)
        ti = Tcells{i};
        if numel(ti) >= 2
            t_starts(end+1) = ti(1); %#ok<AGROW>
            t_ends(end+1)   = ti(end);
            di = diff(ti); di = di(isfinite(di) & di>0);
            if ~isempty(di), dts(end+1) = median(di); end %#ok<AGROW>
        end
    end
    t_min = max(t_starts); t_max = min(t_ends);
    if isempty(dts) || ~isfinite(t_min) || ~isfinite(t_max) || t_max<=t_min
        warning('Skipping %s — could not build cohort full-trace grid.', ck);
        continue;
    end
    dtMed = median(dts);
    tCoh  = t_min:dtMed:t_max;

    % Interpolate each mouse onto cohort grid
    nM = numel(Tcells);
    D = nan(nM, numel(tCoh));
    Z = nan(nM, numel(tCoh));
    for i = 1:nM
        try
            D(i,:) = interp1(Tcells{i}, Dcells{i}, tCoh, 'linear', 'extrap');
            Z(i,:) = interp1(Tcells{i}, Zcells{i}, tCoh, 'linear', 'extrap');
        catch
        end
    end

    % Cohort stats
    nnD = sum(isfinite(D),1); nnZ = sum(isfinite(Z),1);
    dM  = mean(D,1,'omitnan');
    dSE = std(D,1,1,'omitnan') ./ sqrt(max(nnD,1));
    zM  = mean(Z,1,'omitnan');
    zSE = std(Z,1,1,'omitnan') ./ sqrt(max(nnZ,1));

    % Median event times for shading
    evt_median = [];
    if ~isempty(Ecells)
        maxE = 0; for i = 1:numel(Ecells), maxE = max(maxE, numel(Ecells{i})); end
        if maxE > 0
            EV = nan(numel(Ecells), maxE);
            for i = 1:numel(Ecells)
                vi = Ecells{i}; if ~isempty(vi), EV(i,1:numel(vi)) = vi(:)'; end
            end
            evt_median = nanmedian(EV,1);
        end
    end

    % Save CSVs
    writetable(table(tCoh(:), dM(:), dSE(:), nnD(:), ...
        'VariableNames',{'time_s','dFF_mean_pct','dFF_sem_pct','n'}), ...
        fullfile(out, sprintf('cohort_fulltrace_%s_dFF.csv', ck)));
    writetable(table(tCoh(:), zM(:), zSE(:), nnZ(:), ...
        'VariableNames',{'time_s','z_mean','z_sem','n'}), ...
        fullfile(out, sprintf('cohort_fulltrace_%s_z.csv', ck)));

    % Plotting helpers inline
    yvec = @(y) y(isfinite(y));
    padYL = @(y) (isempty(yvec(y)))*[-1 1] + (~isempty(yvec(y))) * ...
                 [ min(yvec(y)) - 0.05*(range(yvec(y))+eps), ...
                   max(yvec(y)) + 0.05*(range(yvec(y))+eps) ];

    % Decimate + smooth for plotting only
    sw = max(1, round(max(1e-6, smooth_plot_s) / dtMed));
    ycoh_d = movmean(dM, sw, 'omitnan');
    ycoh_z = movmean(zM, sw, 'omitnan');
    if numel(tCoh) > MAXPLOTPTS
        idxP = round(linspace(1,numel(tCoh),MAXPLOTPTS));
    else
        idxP = 1:numel(tCoh);
    end

    % ---- Full-trace cohort dFF ----
    tP = tCoh(idxP); yP = ycoh_d(idxP);
    lo = (dM - dSE); hi = (dM + dSE); loP = lo(idxP); hiP = hi(idxP);
    yl = padYL([yP(:); loP(:); hiP(:)]');

    fig=figure('Color','w','Units','pixels','Position',[100 100 FIGW FIGH],'Renderer','painters'); hold on
    ylim(yl); xlim([tCoh(1), tCoh(end)]);
    if ~isempty(evt_median)
        for e = 1:numel(evt_median)
            if isfinite(evt_median(e))
                x0 = evt_median(e); x1 = x0 + Dur;
                patch([x0 x1 x1 x0],[yl(1) yl(1) yl(2) yl(2)], eventCol_full, 'EdgeColor','none','FaceAlpha',1);
            end
        end
    end
    % SEM band (inline, vector-safe)
    X = [tP, fliplr(tP)]; Y = [loP, fliplr(hiP)];
    pg = polyshape(X, Y, 'Simplify', true, 'KeepCollinearPoints', true);
    plot(pg, 'FaceColor', [0.80 0.93 0.85], 'EdgeColor','none');
    plot(tP, yP, 'Color', lineCol_full, 'LineWidth', 2.0);
    xlabel('Time (s)'); ylabel('% \DeltaF/F'); grid on; box on
    title(sprintf('FULL TRACE — %s — %s (%%\\DeltaF/F)', protoLabel, stateStr), 'Interpreter','none');
    savefig(fig, fullfile(out, sprintf('COHORT_fulltrace_%s_dFF.fig', ck)));
    exportgraphics(fig, fullfile(out, sprintf('COHORT_fulltrace_%s_dFF.pdf', ck)), 'ContentType','vector');
    close(fig);

    % ---- Full-trace cohort z ----
    tP = tCoh(idxP); yP = ycoh_z(idxP);
    lo = (zM - zSE); hi = (zM + zSE); loP = lo(idxP); hiP = hi(idxP);
    yl = padYL([yP(:); loP(:); hiP(:)]');

    fig=figure('Color','w','Units','pixels','Position',[100 100 FIGW FIGH],'Renderer','painters'); hold on
    ylim(yl); xlim([tCoh(1), tCoh(end)]);
    if ~isempty(evt_median)
        for e = 1:numel(evt_median)
            if isfinite(evt_median(e))
                x0 = evt_median(e); x1 = x0 + Dur;
                patch([x0 x1 x1 x0],[yl(1) yl(1) yl(2) yl(2)], eventCol_full, 'EdgeColor','none','FaceAlpha',1);
            end
        end
    end
    X = [tP, fliplr(tP)]; Y = [loP, fliplr(hiP)];
    pg = polyshape(X, Y, 'Simplify', true, 'KeepCollinearPoints', true);
    plot(pg, 'FaceColor', [0.80 0.93 0.85], 'EdgeColor','none');
    plot(tP, yP, 'Color', lineCol_full, 'LineWidth', 2.0);
    xlabel('Time (s)'); ylabel('z-score'); grid on; box on
    title(sprintf('FULL TRACE — %s — %s (z)', protoLabel, stateStr), 'Interpreter','none');
    savefig(fig, fullfile(out, sprintf('COHORT_fulltrace_%s_z.fig', ck)));
    exportgraphics(fig, fullfile(out, sprintf('COHORT_fulltrace_%s_z.pdf', ck)), 'ContentType','vector');
    close(fig);
end
disp('Cohort full-trace averages: DONE.');

%% 5b) CROPPED FULL-TRACE COHORT (choose window, then run this section)

% --- Choose crop mode ---
%   'absolute'          -> use [t0, t1] in seconds on the cohort time axis
%   'relative_to_event' -> use [pre, post] in seconds relative to the FIRST
%                          median stim start (evt_median(1)) detected across mice
crop_mode   = 'relative_to_event';   % 'absolute' or 'relative_to_event'

% --- Define your window based on crop_mode ---
crop_window = [-5, 25];   % if 'relative_to_event': [pre, post] seconds
% crop_window = [120, 240]; % if 'absolute': [t0, t1] seconds on tCoh

% --- Appearance (reuse your params) ---
semFace = [0.80 0.93 0.85];

for ik = 1:numel(Klist)
    ck = char(Klist(ik));
    if ~isKey(KEY_FULL_t, ck) || ~isKey(KEY_FULL_dFF, ck) || ~isKey(KEY_FULL_z, ck), continue; end
    Tcells = KEY_FULL_t(ck);
    Dcells = KEY_FULL_dFF(ck);
    Zcells = KEY_FULL_z(ck);
    Ecells = {}; if isKey(KEY_EVT_T, ck), Ecells = KEY_EVT_T(ck); end

    tok = regexp(ck, '(?<Hz>\d+)Hz_(?<Dur>\d+)s_(?<state>\w+)', 'names', 'once');
    Dur = str2double(tok.Dur);
    protoLabel = sprintf('%s Hz × %s s', tok.Hz, tok.Dur);
    stateStr   = tok.state;

    % ---- Rebuild the cohort grid (same as §5) ----
    t_starts = []; t_ends = []; dts = [];
    for i = 1:numel(Tcells)
        ti = Tcells{i};
        if numel(ti) >= 2
            t_starts(end+1) = ti(1); %#ok<AGROW>
            t_ends(end+1)   = ti(end);
            di = diff(ti); di = di(isfinite(di) & di>0);
            if ~isempty(di), dts(end+1) = median(di); end %#ok<AGROW>
        end
    end
    t_min = max(t_starts); t_max = min(t_ends);
    if isempty(dts) || ~isfinite(t_min) || ~isfinite(t_max) || t_max<=t_min
        warning('Skipping %s — could not build cohort full-trace grid.', ck);
        continue;
    end
    dtMed = median(dts);
    tCoh  = t_min:dtMed:t_max;

    % Interpolate each mouse onto cohort grid
    nM = numel(Tcells);
    D = nan(nM, numel(tCoh));
    Z = nan(nM, numel(tCoh));
    for i = 1:nM
        try
            D(i,:) = interp1(Tcells{i}, Dcells{i}, tCoh, 'linear', 'extrap');
            Z(i,:) = interp1(Tcells{i}, Zcells{i}, tCoh, 'linear', 'extrap');
        catch
        end
    end

    % Median event times (for relative cropping & shading)
    evt_median = [];
    if ~isempty(Ecells)
        maxE = 0; for i = 1:numel(Ecells), maxE = max(maxE, numel(Ecells{i})); end
        if maxE > 0
            EV = nan(numel(Ecells), maxE);
            for i = 1:numel(Ecells)
                vi = Ecells{i}; if ~isempty(vi), EV(i,1:numel(vi)) = vi(:)'; end
            end
            evt_median = nanmedian(EV,1);
        end
    end

    % ---- Choose crop indices ----
    switch lower(crop_mode)
        case 'absolute'
            t0 = crop_window(1);
            t1 = crop_window(2);
        case 'relative_to_event'
            if isempty(evt_median) || ~isfinite(evt_median(1))
                warning('No event to align for %s; skipping.', ck);
                continue;
            end
            t0 = evt_median(1) + crop_window(1);
            t1 = evt_median(1) + crop_window(2);
        otherwise
            error('Unknown crop_mode: %s', crop_mode);
    end
    if t1 <= t0, warning('Bad crop window for %s; skipping.', ck); continue; end

    mask = (tCoh >= t0) & (tCoh <= t1);
    if ~any(mask), warning('Crop window outside data for %s; skipping.', ck); continue; end

    tC = tCoh(mask);
    Dm = mean(D(:,mask), 1, 'omitnan');
    Dz = std(D(:,mask), 1, 1, 'omitnan') ./ sqrt(max(sum(isfinite(D(:,mask)),1),1));
    Zm = mean(Z(:,mask), 1, 'omitnan');
    Zz = std(Z(:,mask), 1, 1, 'omitnan') ./ sqrt(max(sum(isfinite(Z(:,mask)),1),1));
    nD = sum(isfinite(D(:,mask)),1);
    nZ = sum(isfinite(Z(:,mask)),1);

    % Save cropped CSVs
    writetable(table(tC(:), Dm(:), Dz(:), nD(:), ...
        'VariableNames',{'time_s','dFF_mean_pct','dFF_sem_pct','n'}), ...
        fullfile(out, sprintf('COHORT_fulltrace_%s_dFF_CROPPED.csv', ck)));
    writetable(table(tC(:), Zm(:), Zz(:), nZ(:), ...
        'VariableNames',{'time_s','z_mean','z_sem','n'}), ...
        fullfile(out, sprintf('COHORT_fulltrace_%s_z_CROPPED.csv', ck)));

    % --- Plot helpers (inline) ---
    yvec = @(y) y(isfinite(y));
    padYL = @(y) (isempty(yvec(y)))*[-1 1] + (~isempty(yvec(y))) * ...
                 [ min(yvec(y)) - 0.05*(range(yvec(y))+eps), ...
                   max(yvec(y)) + 0.05*(range(yvec(y))+eps) ];

    % Decimate for plotting
    if numel(tC) > MAXPLOTPTS, idxP = round(linspace(1,numel(tC),MAXPLOTPTS)); else, idxP = 1:numel(tC); end
    tP = tC(idxP);

    % ==== dFF cropped plot ====
    yP = Dm(idxP); loP = (Dm-Dz); hiP = (Dm+Dz); loP = loP(idxP); hiP = hiP(idxP);
    yl = padYL([yP(:); loP(:); hiP(:)]');

    fig=figure('Color','w','Units','pixels','Position',[120 120 FIGW FIGH],'Renderer','painters'); hold on
    ylim(yl); xlim([tC(1), tC(end)]);
    % Shade the stimulation window(s) if they intersect crop
    if ~isempty(evt_median)
        for e = 1:numel(evt_median)
            xe0 = evt_median(e); xe1 = xe0 + Dur;
            if isfinite(xe0) && (xe1 >= tC(1)) && (xe0 <= tC(end))
                xs0 = max(xe0, tC(1)); xs1 = min(xe1, tC(end));
                patch([xs0 xs1 xs1 xs0], [yl(1) yl(1) yl(2) yl(2)], eventCol_full, 'EdgeColor','none','FaceAlpha',1);
            end
        end
    end
    % SEM band
    X = [tP, fliplr(tP)]; Y = [loP, fliplr(hiP)];
    pg = polyshape(X, Y, 'Simplify', true, 'KeepCollinearPoints', true);
    plot(pg, 'FaceColor', semFace, 'EdgeColor','none');
    plot(tP, yP, 'Color', lineCol_full, 'LineWidth', 2.0);
    xlabel('Time (s)'); ylabel('% \DeltaF/F'); grid on; box on
    ttl = sprintf('CROPPED — %s — %s (%%\\DeltaF/F)', protoLabel, stateStr);
    if strcmpi(crop_mode,'relative_to_event')
        ttl = sprintf('%s   [%.1fs..%.1fs rel 1st stim]', ttl, crop_window(1), crop_window(2));
    else
        ttl = sprintf('%s   [%.1fs..%.1fs abs]', ttl, crop_window(1), crop_window(2));
    end
    title(ttl, 'Interpreter','none');
    savefig(fig, fullfile(out, sprintf('COHORT_fulltrace_%s_dFF_CROPPED.fig', ck)));
    exportgraphics(fig, fullfile(out, sprintf('COHORT_fulltrace_%s_dFF_CROPPED.pdf', ck)), 'ContentType','vector');
    close(fig);

    % ==== z cropped plot ====
    yP = Zm(idxP); loP = (Zm-Zz); hiP = (Zm+Zz); loP = loP(idxP); hiP = hiP(idxP);
    yl = padYL([yP(:); loP(:); hiP(:)]');

    fig=figure('Color','w','Units','pixels','Position',[120 120 FIGW FIGH],'Renderer','painters'); hold on
    ylim(yl); xlim([tC(1), tC(end)]);
    if ~isempty(evt_median)
        for e = 1:numel(evt_median)
            xe0 = evt_median(e); xe1 = xe0 + Dur;
            if isfinite(xe0) && (xe1 >= tC(1)) && (xe0 <= tC(end))
                xs0 = max(xe0, tC(1)); xs1 = min(xe1, tC(end));
                patch([xs0 xs1 xs1 xs0], [yl(1) yl(1) yl(2) yl(2)], eventCol_full, 'EdgeColor','none','FaceAlpha',1);
            end
        end
    end
    X = [tP, fliplr(tP)]; Y = [loP, fliplr(hiP)];
    pg = polyshape(X, Y, 'Simplify', true, 'KeepCollinearPoints', true);
    plot(pg, 'FaceColor', semFace, 'EdgeColor','none');
    plot(tP, yP, 'Color', lineCol_full, 'LineWidth', 2.0);
    xlabel('Time (s)'); ylabel('z-score'); grid on; box on
    ttl = sprintf('CROPPED — %s — %s (z)', protoLabel, stateStr);
    if strcmpi(crop_mode,'relative_to_event')
        ttl = sprintf('%s   [%.1fs..%.1fs rel 1st stim]', ttl, crop_window(1), crop_window(2));
    else
        ttl = sprintf('%s   [%.1fs..%.1fs abs]', ttl, crop_window(1), crop_window(2));
    end
    title(ttl, 'Interpreter','none');
    savefig(fig, fullfile(out, sprintf('COHORT_fulltrace_%s_z_CROPPED.fig', ck)));
    exportgraphics(fig, fullfile(out, sprintf('COHORT_fulltrace_%s_z_CROPPED.pdf', ck)), 'ContentType','vector');
    close(fig);
end
disp('CROPPED cohort full-trace averages: DONE.');

%% ===== 6) Per-mouse then across-mice averages for each protocol/state =====
% Requires: TRIAL_t, Klist, KEY_TRIALS_dFF, KEY_TRIALS_z, out

% Storage (maps: key -> struct with fields mean, sem, n)
PERMOUSE_MEAN_dFF = containers.Map('KeyType','char','ValueType','any');  % cell of 1xNt vectors
PERMOUSE_MEAN_z   = containers.Map('KeyType','char','ValueType','any');
COHORT_dFF        = containers.Map('KeyType','char','ValueType','any');  % struct(mean, sem, n)
COHORT_z          = containers.Map('KeyType','char','ValueType','any');

for kk = 1:numel(Klist)
    key = char(Klist(kk));

    % --- pull trial stacks (one cell per mouse; each cell: [nTrials x Nt]) ---
    if ~isKey(KEY_TRIALS_dFF, key) || ~isKey(KEY_TRIALS_z, key)
        fprintf('Key %s has no trial stacks — skipping.\n', key);
        continue;
    end
    trialsD_cells = KEY_TRIALS_dFF(key);
    trialsZ_cells = KEY_TRIALS_z(key);

        % --- PER-MOUSE means across stimulations (trials) ---
    perMouse_dFF = {};  % each element 1xNt (padded to TRIAL_t)
    perMouse_z   = {};
    Nt = numel(TRIAL_t);

    for m = 1:numel(trialsD_cells)
        TD = trialsD_cells{m};   % [nTrials x Nt?] dFF
        TZ = trialsZ_cells{m};   % [nTrials x Nt?] z
        if isempty(TD) || isempty(TZ), continue; end

        % mean across trials (dim 1), ignore NaNs
        mDk = mean(TD, 1, 'omitnan');
        mZk = mean(TZ, 1, 'omitnan');

        % pad to Nt so all per-mouse vectors align
        mD = NaN(1, Nt); mZ = NaN(1, Nt);
        nk = min(Nt, numel(mDk));
        mD(1:nk) = mDk(1:nk);
        mZ(1:nk) = mZk(1:nk);

        % skip if completely NaN
        if all(~isfinite(mD)) && all(~isfinite(mZ)), continue; end

        perMouse_dFF{end+1} = mD; %#ok<AGROW>
        perMouse_z{end+1}   = mZ; %#ok<AGROW>

        % Optional: save each mouse mean to CSV (contiguous index for saved files)
        try
            mIdx = numel(perMouse_dFF);  % contiguous index in case of skipped mice
            T = table(TRIAL_t(:), mD(:), mZ(:), 'VariableNames', {'time_s','dFF_mean_pct','z_mean'});
            writetable(T, fullfile(out, sprintf('permouse_%s_mouse%02d_mean.csv', key, mIdx)));
        catch
        end
    end


    % store per-mouse means
    PERMOUSE_MEAN_dFF(key) = perMouse_dFF;
    PERMOUSE_MEAN_z(key)   = perMouse_z;

    % --- ACROSS-MICE cohort mean±SEM (on the per-mouse means) ---
    nM = numel(perMouse_dFF);
    if nM == 0
        fprintf('Key %s has 0 mice with data — skipping cohort.\n', key);
        continue;
    end

    Nt = numel(TRIAL_t);
    Dstack = nan(nM, Nt);
    Zstack = nan(nM, Nt);
    for m = 1:nM
        d = perMouse_dFF{m};  Dstack(m, 1:min(Nt,numel(d))) = d(1:min(Nt,numel(d)));
        z = perMouse_z{m};    Zstack(m, 1:min(Nt,numel(z))) = z(1:min(Nt,numel(z)));
    end

    nnD = sum(isfinite(Dstack), 1);
    nnZ = sum(isfinite(Zstack), 1);

    dM  = mean(Dstack, 1, 'omitnan');
    dSE = std(Dstack, 1, 1, 'omitnan') ./ sqrt(max(nnD,1));
    zM  = mean(Zstack, 1, 'omitnan');
    zSE = std(Zstack, 1, 1, 'omitnan') ./ sqrt(max(nnZ,1));
    % --- Hard-mask to this protocol's valid time window ---
    tok = regexp(key, '(?<Hz>\d+)Hz_(?<Dur>\d+)s_(?<state>\w+)', 'names', 'once');
    Dur_key   = str2double(tok.Dur);
    t_end_key = Dur_key + post_event_s;
    
    t_mask = (TRIAL_t >= -pre_event_s - 1e-9) & (TRIAL_t <= t_end_key + 1e-9);
    
    % hide means/SEMs (and n) outside the protocol window
    dM(~t_mask)  = NaN;  zM(~t_mask)  = NaN;
    dSE(~t_mask) = NaN;  zSE(~t_mask) = NaN;
    nnD(~t_mask) = 0;    nnZ(~t_mask) = 0;

    COHORT_dFF(key) = struct('mean', dM, 'sem', dSE, 'n', nnD);
    COHORT_z(key)   = struct('mean', zM, 'sem', zSE, 'n', nnZ);

    % Save cohort CSVs for this protocol/state
    T_d = table(TRIAL_t(:), dM(:), dSE(:), nnD(:), ...
        'VariableNames', {'time_s','dFF_mean_pct','dFF_sem_pct','n_mice'});
    T_z = table(TRIAL_t(:), zM(:), zSE(:), nnZ(:), ...
        'VariableNames', {'time_s','z_mean','z_sem','n_mice'});
    writetable(T_d, fullfile(out, sprintf('cohort_permice_%s_dFF.csv', key)));
    writetable(T_z, fullfile(out, sprintf('cohort_permice_%s_z.csv', key)));
end

% === (optional) Quick plots per key ===
do_quick_plots = true;
if do_quick_plots
    MAXPLOTPTS = 20000;
    comb = @(t,y) y(round(linspace(1,numel(y),min(MAXPLOTPTS,numel(y)))));
    for kk = 1:numel(Klist)
        key = char(Klist(kk));
        if ~isKey(COHORT_dFF,key) || ~isKey(COHORT_z,key), continue; end
        Cd = COHORT_dFF(key); Cz = COHORT_z(key);

        % dFF
        fig = figure('Color','w','Units','pixels','Position',[80 80 920 320]); hold on
        idx = round(linspace(1, numel(TRIAL_t), min(MAXPLOTPTS, numel(TRIAL_t))));
        tP  = TRIAL_t(idx);
        yP  = Cd.mean(idx);
        loP = (Cd.mean - Cd.sem); loP = loP(idx);
        hiP = (Cd.mean + Cd.sem); hiP = hiP(idx);
        % simple fill band
        fill([tP fliplr(tP)], [loP fliplr(hiP)], [0.9 0.95 1.0], 'EdgeColor','none');
        plot(tP, yP, 'LineWidth', 2);
        xlabel('Time (s)'); ylabel('% \DeltaF/F'); grid on; box on
        title(sprintf('Cohort (per-mouse means) — %s (dFF)', key), 'Interpreter','none');
        exportgraphics(fig, fullfile(out, sprintf('cohort_permice_%s_dFF.png', key)), 'Resolution', 200);
        savefig(fig, fullfile(out, sprintf('cohort_permice_%s_dFF.fig', ck)));
        exportgraphics(fig, fullfile(out, sprintf('cohort_permice_%s_dFF.pdf', ck)), 'ContentType','vector');
        close(fig);

        % z
        fig = figure('Color','w','Units','pixels','Position',[80 80 920 320]); hold on
        yP  = Cz.mean(idx);
        loP = (Cz.mean - Cz.sem); loP = loP(idx);
        hiP = (Cz.mean + Cz.sem); hiP = hiP(idx);
        fill([tP fliplr(tP)], [loP fliplr(hiP)], [0.9 0.95 1.0], 'EdgeColor','none');
        plot(tP, yP, 'LineWidth', 2);
        xlabel('Time (s)'); ylabel('z-score'); grid on; box on
        title(sprintf('Cohort (per-mouse means) — %s (z)', key), 'Interpreter','none');
        exportgraphics(fig, fullfile(out, sprintf('cohort_permice_%s_z.png', key)), 'Resolution', 200);
        savefig(fig, fullfile(out, sprintf('cohort_permice_%s_z.fig', ck)));
        exportgraphics(fig, fullfile(out, sprintf('cohort_permice_%s_z.pdf', ck)), 'ContentType','vector');
        close(fig);
    end
end

disp('Per-mouse and across-mice averages complete (dFF & z). CSVs and quick plots saved.');

%% ===== 7a) STATE overlays: all protocols in one plot (dFF and z) =====
% Needs: protoTable (key,Hz,Dur,State), COHORT_dFF, COHORT_z, TRIAL_t, out
if ~exist('COHORT_dFF','var') || ~isa(COHORT_dFF,'containers.Map') || ...
   ~exist('COHORT_z','var')   || ~isa(COHORT_z,'containers.Map')
    error('COHORT_dFF/COHORT_z not found. Run the per-mouse → across-mice averaging section first.');
end
if ~exist('MAXPLOTPTS','var'); MAXPLOTPTS = 20000; end

states_order = ["awake","anaesthesia"];   % must match filename parsing


% ---------- TWEAK HERE (green palette + lightness ranges) ----------
baseLineRGB    = [0.12 0.60 0.24];   % base green for lines
baseBandRGB    = [0.50 0.80 0.60];   % base green for SEM fill (a bit darker than before)
lineAlphaRange = [0.12 0.60];        % darker → lighter for lines   (reduce 2nd value if too light)
bandAlphaRange = [0.30 0.75];        % darker → lighter for bands   (keep bands a bit lighter than lines)
bandFaceAlpha  = 0.40;               % ribbon opacity (0..1). Increase if ribbons too faint
% --------------------------------------------------------------------

mix_with_white = @(c,alpha) (1 - alpha).*c + alpha.*[1 1 1];   % alpha in [0..1]

for s = 1:numel(states_order)
    st = states_order(s);
    T  = protoTable(protoTable.State==st, :);
    if isempty(T), fprintf('No protocols for state %s — skipping.\n', st); continue; end

    % For consistent legend order (ascending)
    T  = sortrows(T, {'Hz','Dur'});

    % Color rank: highest Hz (then longer Dur) = darkest
    Tdesc   = sortrows(T, {'Hz','Dur'}, {'descend','descend'});
    keypair = @(hz,d) sprintf('%d_%d',hz,d);
    descK   = cellfun(@(hz,d) keypair(hz,d), num2cell(Tdesc.Hz), num2cell(Tdesc.Dur), 'uni', 0);
    thisK   = cellfun(@(hz,d) keypair(hz,d), num2cell(T.Hz),   num2cell(T.Dur),       'uni', 0);
    rankIdx = cellfun(@(k) find(strcmp(k, descK), 1, 'first'), thisK);  % 1 = darkest

    np = height(T);

    % Build lightening schedules from the ranges above
    if np == 1
        line_alpha = mean(lineAlphaRange);
        band_alpha = mean(bandAlphaRange);
    else
        line_alpha = linspace(lineAlphaRange(1), lineAlphaRange(2), np);  % darkest → lighter
        band_alpha = linspace(bandAlphaRange(1), bandAlphaRange(2), np);
    end

    % Colors per protocol by rank
    lineRGB  = cell(np,1);
    bandRGB  = cell(np,1);
    for p = 1:np
        lineRGB{p} = mix_with_white(baseLineRGB, line_alpha(rankIdx(p)));
        bandRGB{p} = mix_with_white(baseBandRGB, band_alpha(rankIdx(p)));
    end

 
    % Common decimation index
    idx = round(linspace(1, numel(TRIAL_t), min(MAXPLOTPTS, numel(TRIAL_t))));
    tP  = TRIAL_t(idx);
    
       % ---------- z-score overlay (duration-aware + NaN-safe overlay) ----------
    fig = figure('Color','w','Units','pixels','Position',[60 100 950 360],'Renderer','painters'); hold on
    hLines  = gobjects(1,np);
    labels  = cell(1,np);

    % (1) plot ALL SEM bands first (per-key masked), then send to back
    for p = 1:np
        key = char(T.key(p));  if ~isKey(COHORT_z,key), continue; end
        Cz  = COHORT_z(key);

        % mask this protocol to its valid time window
        t_end_key = T.Dur(p) + post_event_s;
        tmaskFull = (TRIAL_t >= -pre_event_s - 1e-9) & (TRIAL_t <= t_end_key + 1e-9);

        idxKey = idx(tmaskFull(idx));            % decimated AND masked indices
        if isempty(idxKey), continue; end

        tPk = TRIAL_t(idxKey);
        yPk = Cz.mean(idxKey);
        loK = (Cz.mean - Cz.sem); loK = loK(idxKey);
        hiK = (Cz.mean + Cz.sem); hiK = hiK(idxKey);

        % draw NaN-safe ribbon only over contiguous finite runs
        finite = isfinite(tPk) & isfinite(loK) & isfinite(hiK);
        b = diff([false, finite, false]);
        rs = find(b==1); re = find(b==-1)-1;
        for r = 1:numel(rs)
            i = rs(r); j = re(r);
            X = [tPk(i:j), fliplr(tPk(i:j))];
            Y = [loK(i:j), fliplr(hiK(i:j))];
            pg = polyshape(X, Y, 'Simplify', true, 'KeepCollinearPoints', true);
            plot(pg, 'FaceColor', bandRGB{p}, 'EdgeColor','none', ...
                 'FaceAlpha', bandFaceAlpha, 'HandleVisibility','off');
        end

        % legend label: n within this window
        nMasked = Cz.n(tmaskFull);
        nMasked = nMasked(isfinite(nMasked));
        labels{p} = sprintf('%d Hz × %d s (n=%d)', T.Hz(p), T.Dur(p), max([0,nMasked(:)']));
    end
    try, uistack(findobj(gca,'Type','Polygon'),'bottom'); end

    % (2) plot LINES from darkest → lightest so the light ones are on top
    [~, ordDarkToLight] = sort(rankIdx, 'ascend');   % 1=darkest ... np=lightest
    for k = 1:numel(ordDarkToLight)
        p   = ordDarkToLight(k);
        key = char(T.key(p));  if ~isKey(COHORT_z,key), continue; end
        Cz  = COHORT_z(key);

        t_end_key = T.Dur(p) + post_event_s;
        tmaskFull = (TRIAL_t >= -pre_event_s - 1e-9) & (TRIAL_t <= t_end_key + 1e-9);
        idxKey = idx(tmaskFull(idx));  if isempty(idxKey), continue; end

        tPk = TRIAL_t(idxKey);
        yPk = Cz.mean(idxKey);

        finLine = isfinite(tPk) & isfinite(yPk);
        if any(finLine)
            hLines(p) = plot(tPk(finLine), yPk(finLine), 'Color', lineRGB{p}, 'LineWidth', 2.2);
        end
    end

    xlabel('Time (s)'); ylabel('z-score'); grid on; box on
    title(sprintf('%s — All protocols (z)', upper(char(st))));
    valid = isgraphics(hLines);
    if any(valid), legend(hLines(valid), labels(valid), 'Location','bestoutside'); end
    exportgraphics(fig, fullfile(out, sprintf('STATE_%s_all_protocols_z.pdf', upper(char(st)))), 'ContentType','vector');
    exportgraphics(fig, fullfile(out, sprintf('STATE_%s_all_protocols_z.png', upper(char(st)))), 'Resolution', 200);
    close(fig);

    % ---------- %ΔF/F overlay (same treatment) ----------
    fig = figure('Color','w','Units','pixels','Position',[60 100 950 360],'Renderer','painters'); hold on
    hLines  = gobjects(1,np);
    labels  = cell(1,np);

    % bands first
    for p = 1:np
        key = char(T.key(p));  if ~isKey(COHORT_dFF,key), continue; end
        Cd  = COHORT_dFF(key);

        t_end_key = T.Dur(p) + post_event_s;
        tmaskFull = (TRIAL_t >= -pre_event_s - 1e-9) & (TRIAL_t <= t_end_key + 1e-9);
        idxKey = idx(tmaskFull(idx));  if isempty(idxKey), continue; end

        tPk = TRIAL_t(idxKey);
        yPk = Cd.mean(idxKey);
        loK = (Cd.mean - Cd.sem); loK = loK(idxKey);
        hiK = (Cd.mean + Cd.sem); hiK = hiK(idxKey);

        finite = isfinite(tPk) & isfinite(loK) & isfinite(hiK);
        b = diff([false, finite, false]);
        rs = find(b==1); re = find(b==-1)-1;
        for r = 1:numel(rs)
            i = rs(r); j = re(r);
            X = [tPk(i:j), fliplr(tPk(i:j))];
            Y = [loK(i:j), fliplr(hiK(i:j))];
            pg = polyshape(X, Y, 'Simplify', true, 'KeepCollinearPoints', true);
            plot(pg, 'FaceColor', bandRGB{p}, 'EdgeColor','none', ...
                 'FaceAlpha', bandFaceAlpha, 'HandleVisibility','off');
        end

        nMasked = Cd.n(tmaskFull);
        nMasked = nMasked(isfinite(nMasked));
        labels{p} = sprintf('%d Hz × %d s (n=%d)', T.Hz(p), T.Dur(p), max([0,nMasked(:)']));
    end
    try, uistack(findobj(gca,'Type','Polygon'),'bottom'); end

    % lines darkest → lightest
    [~, ordDarkToLight] = sort(rankIdx, 'ascend');
    for k = 1:numel(ordDarkToLight)
        p   = ordDarkToLight(k);
        key = char(T.key(p));  if ~isKey(COHORT_dFF,key), continue; end
        Cd  = COHORT_dFF(key);

        t_end_key = T.Dur(p) + post_event_s;
        tmaskFull = (TRIAL_t >= -pre_event_s - 1e-9) & (TRIAL_t <= t_end_key + 1e-9);
        idxKey = idx(tmaskFull(idx));  if isempty(idxKey), continue; end

        tPk = TRIAL_t(idxKey);
        yPk = Cd.mean(idxKey);

        finLine = isfinite(tPk) & isfinite(yPk);
        if any(finLine)
            hLines(p) = plot(tPk(finLine), yPk(finLine), 'Color', lineRGB{p}, 'LineWidth', 2.2);
        end
    end

    xlabel('Time (s)'); ylabel('% \DeltaF/F'); grid on; box on
    title(sprintf('%s — All protocols (%%\\DeltaF/F)', upper(char(st))));
    valid = isgraphics(hLines);
    if any(valid), legend(hLines(valid), labels(valid), 'Location','bestoutside'); end
    exportgraphics(fig, fullfile(out, sprintf('STATE_%s_all_protocols_dFF.pdf', upper(char(st)))), 'ContentType','vector');
    exportgraphics(fig, fullfile(out, sprintf('STATE_%s_all_protocols_dFF.png', upper(char(st)))), 'Resolution', 200);
    close(fig);

end

%% ===== 7b) STATE small-multiples with SEM + color gradient (compact) =====
% Needs: protoTable (key,Hz,Dur,State), COHORT_dFF, COHORT_z, TRIAL_t, out

if ~exist('COHORT_dFF','var') || ~isa(COHORT_dFF,'containers.Map') || ...
   ~exist('COHORT_z','var')   || ~isa(COHORT_z,'containers.Map')
    error('COHORT_dFF/COHORT_z not found. Run the per-mouse → across-mice averaging section first.');
end
if ~exist('MAXPLOTPTS','var'); MAXPLOTPTS = 20000; end

states_order = ["awake","anaesthesia"];   % columns
nC = numel(states_order);

% ---------- Palette (same idea as before) ----------
baseLineRGB    = [0.12 0.60 0.24];
baseBandRGB    = [0.50 0.80 0.60];
lineAlphaRange = [0.12 0.60];    % darkest → lighter
bandAlphaRange = [0.30 0.75];
bandFaceAlpha  = 0.40;
mix_with_white = @(c,a) (1 - a).*c + a.*[1 1 1];

% ---------- Protocol rows (unique Hz×Dur, sorted) ----------
U  = unique(protoTable(:,{'Hz','Dur'}),'rows');
U  = sortrows(U, {'Hz','Dur'});
nR = height(U);

% Rank for color gradient: highest Hz, then longer Dur = darkest
Udesc = sortrows(U, {'Hz','Dur'}, {'descend','descend'});
rkkey = @(hz,d) sprintf('%d_%d',hz,d);
descK = cellfun(@(hz,d) rkkey(hz,d), num2cell(Udesc.Hz), num2cell(Udesc.Dur), 'uni', 0);
thisK = cellfun(@(hz,d) rkkey(hz,d), num2cell(U.Hz),    num2cell(U.Dur),     'uni', 0);
rankIdx = cellfun(@(k) find(strcmp(k, descK), 1, 'first'), thisK);  % 1=darkest

% Lightness schedules across all protocols
if nR == 1
    line_alpha = mean(lineAlphaRange);
    band_alpha = mean(bandAlphaRange);
else
    line_alpha = linspace(lineAlphaRange(1), lineAlphaRange(2), nR);
    band_alpha = linspace(bandAlphaRange(1), bandAlphaRange(2), nR);
end
lineRGB_byProt = cell(nR,1);
bandRGB_byProt = cell(nR,1);
for r = 1:nR
    lineRGB_byProt{r} = mix_with_white(baseLineRGB, line_alpha(rankIdx(r)));
    bandRGB_byProt{r} = mix_with_white(baseBandRGB, band_alpha(rankIdx(r)));
end

% ---------- Common X & decimation ----------
maxDur   = max(U.Dur);
xlim_all = [-pre_event_s, maxDur + post_event_s];
idxGlobal = round(linspace(1, numel(TRIAL_t), min(MAXPLOTPTS, numel(TRIAL_t))));

% ---------- Scan global y-lims (use mean ± sem) ----------
z_min= inf; z_max=-inf; d_min= inf; d_max=-inf;
for r = 1:nR
    hz = U.Hz(r); du = U.Dur(r);
    for c = 1:nC
        st = states_order(c);
        row = (protoTable.Hz==hz & protoTable.Dur==du & protoTable.State==st);
        if ~any(row), continue; end
        key = char(protoTable.key(find(row,1,'first')));

        % z
        if isKey(COHORT_z,key)
            Cz = COHORT_z(key);
            tmask = (TRIAL_t >= -pre_event_s - 1e-9) & (TRIAL_t <= du + post_event_s + 1e-9);
            idxK  = idxGlobal(tmask(idxGlobal));
            if ~isempty(idxK)
                y  = Cz.mean(idxK);
                lo = (Cz.mean - Cz.sem); lo = lo(idxK);
                hi = (Cz.mean + Cz.sem); hi = hi(idxK);
                yz = [y(:); lo(:); hi(:)];
                yz = yz(isfinite(yz));
                if ~isempty(yz), z_min=min(z_min,min(yz)); z_max=max(z_max,max(yz)); end
            end
        end
        % dFF
        if isKey(COHORT_dFF,key)
            Cd = COHORT_dFF(key);
            tmask = (TRIAL_t >= -pre_event_s - 1e-9) & (TRIAL_t <= du + post_event_s + 1e-9);
            idxK  = idxGlobal(tmask(idxGlobal));
            if ~isempty(idxK)
                y  = Cd.mean(idxK);
                lo = (Cd.mean - Cd.sem); lo = lo(idxK);
                hi = (Cd.mean + Cd.sem); hi = hi(idxK);
                yd = [y(:); lo(:); hi(:)];
                yd = yd(isfinite(yd));
                if ~isempty(yd), d_min=min(d_min,min(yd)); d_max=max(d_max,max(yd)); end
            end
        end
    end
end
% Fallbacks + small padding
if ~isfinite(z_min) || ~isfinite(z_max) || z_min==z_max, z_min=-1; z_max=1; end
if ~isfinite(d_min) || ~isfinite(d_max) || d_min==d_max, d_min=-1; d_max=1; end
pad=0.05;
z_ylim = [z_min - pad*(z_max-z_min), z_max + pad*(z_max-z_min)];
d_ylim = [d_min - pad*(d_max-d_min), d_max + pad*(d_max-d_min)];

% ---------- Compact layout settings ----------
rowH   = 90;        % tile height per row (smaller = more compact)
figW   = 1050; 
figH_z = 120 + rowH*nR;
figH_d = 120 + rowH*nR;
lineWidth = 1.8;
axFont = 8;

% =========================================================
% Figure A: Z-SCORE (rows = protocols, columns = states)
% =========================================================
figZ = figure('Color','w','Units','pixels','Position',[60 60 figW figH_z],'Renderer','painters');
tiledlayout(nR, nC, 'TileSpacing','compact','Padding','compact');

for r = 1:nR
    hz = U.Hz(r); du = U.Dur(r);
    colLine = lineRGB_byProt{r};
    colBand = bandRGB_byProt{r};

    for c = 1:nC
        st = states_order(c);
        nexttile; hold on; box off; grid off; set(gca,'FontSize',axFont);

        row = (protoTable.Hz==hz & protoTable.Dur==du & protoTable.State==st);
        if any(row)
            key = char(protoTable.key(find(row,1,'first')));
            if isKey(COHORT_z, key)
                Cz    = COHORT_z(key);
                tmask = (TRIAL_t >= -pre_event_s - 1e-9) & (TRIAL_t <= du + post_event_s + 1e-9);
                idxK  = idxGlobal(tmask(idxGlobal));
                if ~isempty(idxK)
                    tP  = TRIAL_t(idxK);
                    yP  = Cz.mean(idxK);
                    loP = (Cz.mean - Cz.sem); loP = loP(idxK);
                    hiP = (Cz.mean + Cz.sem); hiP = hiP(idxK);

                    fin = isfinite(tP) & isfinite(loP) & isfinite(hiP);
                    b = diff([false, fin, false]);
                    rs = find(b==1); re = find(b==-1)-1;
                    for rr = 1:numel(rs)
                        i = rs(rr); j = re(rr);
                        fill([tP(i:j) fliplr(tP(i:j))], [loP(i:j) fliplr(hiP(i:j))], ...
                             colBand, 'EdgeColor','none', 'FaceAlpha', bandFaceAlpha);
                    end
                    finLine = isfinite(tP) & isfinite(yP);
                    if any(finLine)
                        plot(tP(finLine), yP(finLine), 'Color', colLine, 'LineWidth', lineWidth);
                    end
                end
            end
        end

        %xlim(xlim_all); ylim(z_ylim);
        xlim([-5 35]); ylim(z_ylim);
        % ---- highlight event duration (z) ----
        plot([0 0], z_ylim, ':', 'Color',[0.25 0.25 0.25], 'LineWidth', 0.7);   % stim start
        plot([du du], z_ylim, ':',  'Color',[0.25 0.25 0.25], 'LineWidth', 0.7); % stim end

        if r==1, title(upper(char(st))); end
        if c==1, ylabel(sprintf('%d Hz × %d s', hz, du)); end
        if r==nR, xlabel('Time (s)'); else, set(gca,'XTickLabel',[]); end
    end
end
sgtitle('ALL PROTOCOLS — z-score (rows = protocols; columns = state)');
exportgraphics(figZ, fullfile(out, 'STATE_smallmultiples_all_protocols_z.pdf'), 'ContentType','vector');
exportgraphics(figZ, fullfile(out, 'STATE_smallmultiples_all_protocols_z.png'), 'Resolution', 200);
close(figZ);

% =========================================================
% Figure B: %ΔF/F (rows = protocols, columns = states)
% =========================================================
figD = figure('Color','w','Units','pixels','Position',[60 60 figW figH_d],'Renderer','painters');
tiledlayout(nR, nC, 'TileSpacing','compact','Padding','compact');

for r = 1:nR
    hz = U.Hz(r); du = U.Dur(r);
    colLine = lineRGB_byProt{r};
    colBand = bandRGB_byProt{r};

    for c = 1:nC
        st = states_order(c);
        nexttile; hold on; box off; grid off; set(gca,'FontSize',axFont);

        row = (protoTable.Hz==hz & protoTable.Dur==du & protoTable.State==st);
        if any(row)
            key = char(protoTable.key(find(row,1,'first')));
            if isKey(COHORT_dFF, key)
                Cd    = COHORT_dFF(key);
                tmask = (TRIAL_t >= -pre_event_s - 1e-9) & (TRIAL_t <= du + post_event_s + 1e-9);
                idxK  = idxGlobal(tmask(idxGlobal));
                if ~isempty(idxK)
                    tP  = TRIAL_t(idxK);
                    yP  = Cd.mean(idxK);
                    loP = (Cd.mean - Cd.sem); loP = loP(idxK);
                    hiP = (Cd.mean + Cd.sem); hiP = hiP(idxK);

                    fin = isfinite(tP) & isfinite(loP) & isfinite(hiP);
                    b = diff([false, fin, false]);
                    rs = find(b==1); re = find(b==-1)-1;
                    for rr = 1:numel(rs)
                        i = rs(rr); j = re(rr);
                        fill([tP(i:j) fliplr(tP(i:j))], [loP(i:j) fliplr(hiP(i:j))], ...
                             colBand, 'EdgeColor','none', 'FaceAlpha', bandFaceAlpha);
                    end
                    finLine = isfinite(tP) & isfinite(yP);
                    if any(finLine)
                        plot(tP(finLine), yP(finLine), 'Color', colLine, 'LineWidth', lineWidth);
                    end
                end
            end
        end

        %xlim(xlim_all); ylim(d_ylim);
         xlim([-5 35]); ylim(d_ylim);
        % ---- highlight event duration (dFF) ----
        plot([0 0], d_ylim, ':', 'Color',[0.25 0.25 0.25], 'LineWidth', 0.7);   % stim start
        plot([du du], d_ylim, ':',  'Color',[0.25 0.25 0.25], 'LineWidth', 0.7); % stim end
  

        if r==1, title(upper(char(st))); end
        if c==1, ylabel(sprintf('%d Hz × %d s', hz, du)); end
        if r==nR, xlabel('Time (s)'); else, set(gca,'XTickLabel',[]); end
    end
end
sgtitle('ALL PROTOCOLS — %\DeltaF/F (rows = protocols; columns = state)');
exportgraphics(figD, fullfile(out, 'STATE_smallmultiples_all_protocols_dFF.pdf'), 'ContentType','vector');
exportgraphics(figD, fullfile(out, 'STATE_smallmultiples_all_protocols_dFF.png'), 'Resolution', 200);
close(figD);



%% ===== 8) Heatmaps per protocol: stim index × time, averaged across mice (WHITE→GREEN, fixed [-10,50], no gaps, 0 pinned) =====
% Needs: KEY_TRIALS_z / KEY_TRIALS_dFF, protoTable, TRIAL_t, out

metric = 'dFF';   % 'z' or 'dFF'
if strcmpi(metric,'z')
    KEY_TRIALS = KEY_TRIALS_z;  zlabel = 'z-score';
else
    KEY_TRIALS = KEY_TRIALS_dFF; zlabel = '% \DeltaF/F';
end

% ---- smoothing (Gaussian) ----
sig_t = 0.2;    % seconds along time axis (0 => off)
sig_e = 0.2;    % across stim index (rows) (0 => off)

% ---- fixed display window (relative to stim) ----
WIN = [-5, 35];

% Build a global target time axis from TRIAL_t spacing (ensures perfect 0)
dt0 = median(diff(TRIAL_t));
npts = max(2, round((WIN(2) - WIN(1))/dt0) + 1);
tTarget = linspace(WIN(1), WIN(2), npts);
[~, iz0] = min(abs(tTarget));  tTarget(iz0) = 0;  % pin exact zero

% ---- ticks: fixed so 0 is visible ----
XTICKS = [-5 0 10 20 30 40];

% ---- helpers ----
UD = unique(protoTable(:,{'Hz','Dur'}),'rows');
UD = sortrows(UD, {'Hz','Dur'});
states_order = ["awake","anaesthesia"];
nProt = height(UD);
Nt    = numel(TRIAL_t);

AllHeat = cell(nProt, numel(states_order));
AllT    = cell(nProt, numel(states_order));   % will be tTarget for populated tiles

% gausswin fallback (if Signal Toolbox missing)
if exist('gausswin','file')
    gwin = @(n) gausswin(n);
else
    gwin = @(n) exp(-0.5*((linspace(-3,3,max(3,n))).^2))'; % simple Gaussian
end


for r = 1:nProt
    Hz  = UD.Hz(r);
    Dur = UD.Dur(r);

    for c = 1:numel(states_order)
        st  = states_order(c);
        key = sprintf('%02dHz_%02ds_%s', Hz, Dur, st);

        if ~isKey(KEY_TRIALS, key)
            AllHeat{r,c} = []; AllT{r,c} = [];
            continue;
        end
        MTrials = KEY_TRIALS(key);
        if isempty(MTrials)
            AllHeat{r,c} = []; AllT{r,c} = [];
            continue;
        end

        % Max # stim rows across mice
        nStimMax = 0;
        for m = 1:numel(MTrials)
            if ~isempty(MTrials{m})
                nStimMax = max(nStimMax, size(MTrials{m},1));
            end
        end
        if nStimMax==0
            AllHeat{r,c} = []; AllT{r,c} = [];
            continue;
        end

        % Average across mice per stim index on the original TRIAL_t grid
        H = nan(nStimMax, Nt);
        for sidx = 1:nStimMax
            rowStack = nan(numel(MTrials), Nt);
            rowLens  = zeros(numel(MTrials),1);
            for m = 1:numel(MTrials)
                X = MTrials{m};
                if isempty(X) || size(X,1) < sidx, continue; end
                row   = X(sidx,:);
                ncopy = min(numel(row), Nt);
                rowStack(m,1:ncopy) = row(1:ncopy);
                rowLens(m) = ncopy;
            end
            validLens = rowLens(rowLens>0);
            if isempty(validLens), continue; end
            nMin = max(1, min(validLens));
            H(sidx,1:nMin) = mean(rowStack(:,1:nMin), 1, 'omitnan');
        end

        % optional smoothing (on the original grid)
        Hs = H;
        if (sig_t>0) || (sig_e>0)
            dt = median(diff(TRIAL_t));
            sigCol = max(1, round(sig_t / max(dt, eps)));
            sigRow = max(0, sig_e);
            if sigRow>0, k1 = gwin(2*ceil(3*sigRow)+1); k1 = k1/sum(k1); else, k1 = 1; end
            if sigCol>0, k2 = gwin(2*ceil(3*sigCol)+1); k2 = k2/sum(k2); else, k2 = 1; end
            Hs = conv2(conv2(Hs, k1, 'same'), k2', 'same');
        end

        % ---- Regrid to FIXED global time axis [-10, 50] with EXTRAP (no NaNs) ----
        % rows x time
        % no extrapolation -> NaNs outside support
        Hreg = (interp1(TRIAL_t, Hs.', tTarget, 'nearest', 'extrap')).';

         % --- Drop leading all-NaN columns so rows start at first real sample
        colHasFinite    = any(isfinite(Hreg), 1);
        firstFiniteCol  = find(colHasFinite, 1, 'first');
        if ~isempty(firstFiniteCol) && firstFiniteCol > 1
            Hreg    = Hreg(:, firstFiniteCol:end);
            tTarget = tTarget(firstFiniteCol:end);
        end

        % OPTIONAL: clamp extrapolation to edge values (avoids unrealistic slopes)
        % left = repmat(Hs(:,1), 1, numel(tTarget));
        % right= repmat(Hs(:,end),1, numel(tTarget));
        % Hreg(:, tTarget<TRIAL_t(1)) = left(:, tTarget<TRIAL_t(1));
        % Hreg(:, tTarget>TRIAL_t(end))= right(:, tTarget>TRIAL_t(end));

        AllHeat{r,c} = Hreg;
        AllT{r,c}    = tTarget;
    end
end

% ---- global color range across tiles ----
vmin = +inf; vmax = -inf;
for r = 1:nProt
    for c = 1:numel(states_order)
        H = AllHeat{r,c};
        if isempty(H), continue; end
        vmin = min(vmin, min(H(:), [], 'omitnan'));
        vmax = max(vmax, max(H(:), [], 'omitnan'));
    end
end
if ~isfinite(vmin) || ~isfinite(vmax)
    error('No data found to plot heatmaps.');
end

% White→Dark-Green colormap
lineCol = [0.12 0.60 0.24];
ncm = 256;
cmapWG = [ linspace(1, lineCol(1), ncm)', ...
           linspace(1, lineCol(2), ncm)', ...
           linspace(1, lineCol(3), ncm)' ];

% ---- Plot: 2 columns (awake | anaesthesia), rows = protocols; uniform ticks ----
nCols = numel(states_order);
figH = max(300, 80*nProt);
fig = figure('Color','w','Units','pixels','Position',[60 50 1100 figH],'Renderer','painters');
tiledlayout(nProt, nCols, 'TileSpacing','compact', 'Padding','compact');

for r = 1:nProt
    for c = 1:nCols
        tileIdx = (r-1)*nCols + c;
        nexttile(tileIdx);
        H = AllHeat{r,c};
        t = AllT{r,c};   % == tTarget
        if isempty(H)
            axis off; text(0.5,0.5,'no data','HorizontalAlignment','center');
        else
            imagesc(t, 1:size(H,1), H);
            set(gca,'YDir','normal'); caxis([vmin vmax]); colormap(gca, cmapWG);

            % Y ticks
            if size(H,1) <= 8
                yticks(1:size(H,1));
            else
                yticks(unique(round(linspace(1,size(H,1),5))));
            end
            if c==1
                ylabel(sprintf('%d Hz × %d s\nStim #', UD.Hz(r), UD.Dur(r)));
            else
                ylabel('Stim #');
            end

            % X axis: fixed [-10, 50] with ticks including 0
            xlim([t(1) WIN(2)]);                                   % start where data starts
            xticks(XTICKS(XTICKS >= t(1) & XTICKS <= WIN(2)));     % keep ticks within view


            if r < nProt
                set(gca,'XTickLabel', []);  % keep ticks for alignment, hide labels except last row
            else
                xlabel('Time (s)');
            end

            if r==1
                title(upper(char(states_order(c))), 'Interpreter','none');
            end
            box on
        end
    end
end

cb = colorbar; cb.Label.String = zlabel;

if ~exist('out','var') || ~isfolder(out), out = pwd; end
exportgraphics(fig, fullfile(out, sprintf('HEATMAPS_byStim_%s_white2green_FIXED.pdf', metric)), 'ContentType','vector');
exportgraphics(fig, fullfile(out, sprintf('HEATMAPS_byStim_%s_white2green_FIXED.png', metric)), 'Resolution', 220);

%% ===== 9) BARPLOTS (from trial stacks) + significance asterisks =====
% Uses KEY_TRIALS_z / KEY_TRIALS_dFF (trials: nStim × Nt per mouse)
% Each mouse value = mean over time [0..Dur] averaged across that mouse's trials

% ---------- Settings ----------
metric_type = 'dFF';      % 'z' or 'dFF'
summary_win = 'peak';   % 'stim' -> mean over [0..Dur]; 'peak' -> max in [0..Dur]
states_order = ["awake","anaesthesia"];

% Aesthetics (green gradient; darkest = highest Hz, then longer Dur)
baseLineRGB = [0.12 0.60 0.24];
mix_white   = @(c,a) (1-a).*c + a.*[1 1 1];
line_alpha_default = linspace(0.05, 0.55, 12);  % supports up to 12 prot
dotSize     = 28;
errWidth    = 1.6;
connCol     = [0.4 0.4 0.4];
connAlpha   = 0.6;

% Bracket/asterisk styling
bracketWidth   = 0.06;      % horizontal half-width of bracket tips (in x units)
starFontSize   = 12;
yPadBars       = 0.06;      % pad above top bar as a fraction of y-range
yStepAnnotFrac = 0.08;      % vertical step between stacked annotations (fraction of y-range)

% ---------- Pick trials map ----------
if strcmpi(metric_type,'z')
    KEY_TRIALS = KEY_TRIALS_z;  ylab = 'z-score';
else
    KEY_TRIALS = KEY_TRIALS_dFF; ylab = '% \DeltaF/F';
end

% ---------- Protocol list in fixed order ----------
UD = unique(protoTable(:,{'Hz','Dur'}),'rows');
UD = sortrows(UD, {'Hz','Dur'});
nProt = height(UD);
protLbl = arrayfun(@(i) sprintf('%d Hz \xD7 %d s', UD.Hz(i), UD.Dur(i)), 1:nProt, 'uni', 0);  % × sign

% Rank for colors: highest Hz (then longest Dur) darkest
UDdesc = sortrows(UD, {'Hz','Dur'}, {'descend','descend'});
rkKey  = @(hz,d) sprintf('%d_%d',hz,d);
descK  = cellfun(@(hz,d) rkKey(hz,d), num2cell(UDdesc.Hz), num2cell(UDdesc.Dur), 'uni', 0);
thisK  = cellfun(@(hz,d) rkKey(hz,d), num2cell(UD.Hz),    num2cell(UD.Dur),     'uni', 0);
rankIdx= cellfun(@(k) find(strcmp(k,descK),1,'first'), thisK);
line_alpha = line_alpha_default(1:nProt);
protCols = arrayfun(@(r) mix_white(baseLineRGB, line_alpha(r)), rankIdx, 'uni', 0);

% ---------- Build mice×protocol matrices per state from trial stacks ----------
state_mats = struct();
for s = 1:numel(states_order)
    st = states_order(s);

    % Discover maximum mouse index present in any key for this state
    maxM = 0;
    for p = 1:nProt
        key = sprintf('%02dHz_%02ds_%s', UD.Hz(p), UD.Dur(p), st);
        if isKey(KEY_TRIALS, key)
            MTrials = KEY_TRIALS(key);
            maxM = max(maxM, numel(MTrials));
        end
    end
    if maxM==0
        state_mats.(char(st)).M = nan(0, nProt);
        continue
    end

    Mstate = nan(maxM, nProt);   % rows index the cell index of MTrials
    for p = 1:nProt
        Hz  = UD.Hz(p); Dur = UD.Dur(p);
        key = sprintf('%02dHz_%02ds_%s', Hz, Dur, st);
        if ~isKey(KEY_TRIALS, key), continue; end
        MTrials = KEY_TRIALS(key);  % {m} -> trials (nStim × Nt)

        wmask = (TRIAL_t >= 0) & (TRIAL_t <= Dur);
        for m = 1:numel(MTrials)
            X = MTrials{m};   % trials
            if isempty(X), continue; end
            switch lower(summary_win)
                case 'stim'
                    perTrial = mean(X(:, wmask), 2, 'omitnan');          % mean in [0..Dur] per trial
                    Mstate(m, p) = mean(perTrial, 'omitnan');            % avg across that mouse's trials
                case 'peak'
                    perTrial = max(X(:, wmask), [], 2);
                    Mstate(m, p) = mean(perTrial, 'omitnan');
                otherwise
                    error('Unknown summary_win = %s', summary_win);
            end
        end
    end

    state_mats.(char(st)).M = Mstate;           % mice×protocols
end

% ---------- Stats first: collect significant pairs to annotate ----------
sigPairs = struct();  % sigPairs.<state> = table(i,j,p,label)
for s = 1:numel(states_order)
    st = states_order(s);
    M  = state_mats.(char(st)).M;

    % COMPLETE cases for Friedman
    complete = all(isfinite(M),2);
    Mc = M(complete,:);

    thisPairs = table([],[],[],[], 'VariableNames', {'i','j','p','label'});  % indices & star label

    if size(Mc,1) >= 2 && size(Mc,2) >= 2
        try
            [p_main, ~, statsF] = friedman(Mc, 1, 'off'); %#ok<ASGLU>

            % Dunn–Šidák post-hoc
            c = multcompare(statsF, 'CType','dunn-sidak', 'Display','off');  % [i j lower diff upper p]
            if ~isempty(c)
                for k = 1:size(c,1)
                    ii = c(k,1); jj = c(k,2); p = c(k,6);
                    lab = '';
                    if p < 0.001, lab = '***';
                    elseif p < 0.01, lab = '**';
                    elseif p < 0.05, lab = '*';
                    end
                    if ~isempty(lab)
                        thisPairs = [thisPairs; {ii,jj,p,lab}]; %#ok<AGROW>
                    end
                end
            end
        catch
            % Fallback: pairwise Wilcoxon with Holm correction on AVAILABLE pairs
            K = nchoosek(1:nProt,2);
            raw_p = nan(size(K,1),1);
            for k = 1:size(K,1)
                i = K(k,1); j = K(k,2);
                xi = M(:,i); xj = M(:,j);
                v  = isfinite(xi) & isfinite(xj);
                if nnz(v) >= 3
                    try, raw_p(k) = signrank(xi(v), xj(v)); catch, raw_p(k) = NaN; end
                end
            end
            [p_sorted, idx] = sort(raw_p);
            m = sum(isfinite(p_sorted));
            p_holm = nan(size(raw_p));
            for r = 1:m
                p_holm(idx(r)) = min((m - r + 1) * p_sorted(r), 1);
            end
            for k = 1:size(K,1)
                if isfinite(p_holm(k))
                    p = p_holm(k);
                    lab = '';
                    if p < 0.001, lab = '***';
                    elseif p < 0.01, lab = '**';
                    elseif p < 0.05, lab = '*';
                    end
                    if ~isempty(lab)
                        thisPairs = [thisPairs; {K(k,1), K(k,2), p, lab}]; %#ok<AGROW>
                    end
                end
            end
        end
    end
    sigPairs.(char(st)) = thisPairs;
end

% ---------- Plot: two panels (AWAKE | ANAESTHESIA) with annotations ----------
figH = 430;
fig = figure('Color','w','Units','pixels','Position',[50 80 1100 figH],'Renderer','painters');
tiledlayout(1, numel(states_order), 'TileSpacing','compact', 'Padding','compact');

for s = 1:numel(states_order)
    st = states_order(s);
    nexttile(s); hold on
    M = state_mats.(char(st)).M;

    % Bars = mean of mice; errorbars = SEM across mice
    mu  = mean(M,1,'omitnan');
    n   = sum(isfinite(M),1);
    sem = std(M,0,1,'omitnan') ./ sqrt(max(n,1));

    % draw bars + errorbars
    
    bh = gobjects(nProt,1);
    for p = 1:nProt
        bh(p) = bar(p, mu(p), 0.5, 'FaceColor', protCols{p}, 'EdgeColor', 'none');
    end
    errorbar(1:nProt, mu, sem, 'k', 'LineStyle','none', 'LineWidth', errWidth, 'CapSize', 6);

    % paired dots with connecting lines (only where a mouse has ≥2 values)
    x = 1:nProt;
    for i = 1:size(M,1)
        y = M(i,:);
        if sum(isfinite(y)) >= 2
            plot(x(isfinite(y)), y(isfinite(y)), '-', 'Color', [connCol connAlpha], 'LineWidth', 0.9);
        end
        scatter(x(isfinite(y)), y(isfinite(y)), dotSize, 'filled', ...
            'MarkerFaceColor', [0.15 0.15 0.15], 'MarkerFaceAlpha', 0.85, 'MarkerEdgeColor', 'none');
    end

    % Axes cosmetics
    xlim([0.5, nProt+0.5]);
    set(gca,'XTick',1:nProt,'XTickLabel',protLbl,'XTickLabelRotation',25);
    ylabel(sprintf('%s (%s over [0..Dur])', ylab, summary_win));
    title(upper(char(st))); grid off; box off

    % --- Significance brackets/asterisks ---
    pairsTbl = sigPairs.(char(st));
    if ~isempty(pairsTbl)
        yDataAll = [mu+sem, M(:)'];            % use bars + dots to get range
        yDataAll = yDataAll(isfinite(yDataAll));
        if isempty(yDataAll), yDataAll = 0; end
        yMin = min(yDataAll); yMax = max(yDataAll);
        yRange = max(yMax - yMin, eps);
        baseY  = yMax + yPadBars*yRange;
        yStep  = yStepAnnotFrac*yRange;

        % To reduce overlaps: draw narrower-span pairs first
        pairsTbl.span = abs(pairsTbl.j - pairsTbl.i);
        pairsTbl = sortrows(pairsTbl, {'span','i','j'});

        levelUsed = zeros(0,2);  % [xStart xEnd] for each already-used level row
        levelY    = [];          % y position per row

        for k = 1:height(pairsTbl)
            i = pairsTbl.i(k); j = pairsTbl.j(k); lab = pairsTbl.label{k};

            % find the first free row where this bracket does not overlap existing ones
            row = 1;
            while true
                if row > size(levelUsed,1)
                    % allocate new row
                    levelUsed(row,:) = [i j];
                    levelY(row,1)    = baseY + (row-1)*yStep;
                    break
                else
                    used = levelUsed(row,:);
                    % if non-overlapping (leave at least 1 bar gap), place here
                    if j < used(1)-1 || i > used(2)+1
                        % update span union for that row
                        levelUsed(row,:) = [min(used(1), i) max(used(2), j)];
                        break
                    else
                        row = row + 1;
                    end
                end
            end
            yb = baseY + (row-1)*yStep;

            % draw bracket (two vertical ticks + horizontal top)
            plot([i i], [yb-0.4*yStep yb], 'k', 'LineWidth', 1.0);
            plot([j j], [yb-0.4*yStep yb], 'k', 'LineWidth', 1.0);
            plot([i j], [yb yb], 'k', 'LineWidth', 1.0);

            % asterisk label centered
            text(mean([i j]), yb + 0.15*yStep, lab, ...
                 'HorizontalAlignment','center','VerticalAlignment','bottom', ...
                 'FontSize', starFontSize, 'FontWeight','bold');
        end
        % extend y-limit if needed
        ylim([min([yMin 0]), baseY + max(1, size(levelY,1))*yStep + 0.2*yStep]);
    end
end

% ---------- Save figure ----------
mname_metric = sprintf('BAR_withinState_fromTrials_%s_%s', metric_type, summary_win);
exportgraphics(fig, fullfile(out, [mname_metric '.pdf']),  'ContentType','vector');
exportgraphics(fig, fullfile(out, [mname_metric '.png']),  'Resolution', 200);

disp('Barplots (from trial stacks) saved with significance annotations.')

%% ===== SAVE PEAK VALUES AND STATS FOR PRISM =====

% ---------- Save per-mouse peak matrices (Prism-ready) ----------
try
    writematrix(state_mats.awake.M, ...
        fullfile(out, 'peaks_awake_for_prism.csv'));
    writematrix(state_mats.anaesthesia.M, ...
        fullfile(out, 'peaks_anaesthesia_for_prism.csv'));
    disp('Saved peak matrices for Prism.');
catch
    warning('Could not save peak matrices.');
end

% ---------- Save main Friedman p-values (with extra info) ----------
try
    states = fieldnames(mainP);
    nStates = numel(states);

    pvals   = zeros(nStates,1);
    n_mice  = zeros(nStates,1);
    n_prot  = zeros(nStates,1);

    for idx = 1:nStates
        st = states{idx};
        pvals(idx) = mainP.(st);

        % get matrix used for stats in this state
        M = state_mats.(st).M;          % mice × protocols
        complete = all(isfinite(M),2);  % rows with no NaNs across protocols

        n_mice(idx) = sum(complete);
        n_prot(idx) = size(M,2);
    end

    mainTbl = table(states, n_mice, n_prot, pvals, ...
        'VariableNames', {'State','n_mice_complete','n_protocols','Friedman_p'});

    writetable(mainTbl, fullfile(out, 'STATS_main_Friedman.csv'));
    disp('Saved main Friedman stats (with n and #protocols).');
catch
    warning('Could not save Friedman main effects.');
end

% ---------- Save pairwise post-hoc comparisons (with n per comparison) ----------
try
    for s = 1:numel(states_order)
        st = states_order(s);
        st_char = char(st);

        if ~isfield(state_mats, st_char)
            continue;
        end

        pairsTbl = sigPairs.(st_char);
        if isempty(pairsTbl), continue; end

        M = state_mats.(st_char).M;  % mice × protocols

        % Preallocate
        prot1   = cell(height(pairsTbl),1);
        prot2   = cell(height(pairsTbl),1);
        n_used  = zeros(height(pairsTbl),1);

        for k = 1:height(pairsTbl)
            i = pairsTbl.i(k);
            j = pairsTbl.j(k);

            % Protocol labels for human readability
            prot1{k} = protLbl{pairsTbl.i(k)};
            prot2{k} = protLbl{pairsTbl.j(k)};

            % Number of mice that contributed to this comparison
            xi = M(:,i);
            xj = M(:,j);
            v  = isfinite(xi) & isfinite(xj);
            n_used(k) = nnz(v);
        end

        outTbl = table( ...
            prot1, prot2, ...
            pairsTbl.i, pairsTbl.j, ...
            n_used, ...
            pairsTbl.p, pairsTbl.label, ...
            'VariableNames', {'Protocol1','Protocol2','i','j','n_mice','p_value','SigSymbol'});

        writetable(outTbl, fullfile(out, ['STATS_pairwise_' st_char '.csv']));
    end
    disp('Saved pairwise post-hoc stats (with n per comparison).');
catch
    warning('Could not save pairwise stats.');
end



%% ===== 10) SAVE WORKSPACE + MANUSCRIPT-READY TRACE SUMMARIES ===== ADDED AFTER 1ST REVISIONS

% ------------------------------------------------------------
% A) Save the full workspace as .mat
% ------------------------------------------------------------
workspace_mat_file = fullfile(out, 'ALL_workspace_variables.mat');
save(workspace_mat_file, '-v7.3');
disp(['Saved full workspace: ' workspace_mat_file]);

% ------------------------------------------------------------
% B) Build manuscript-ready TRACE summaries from per-mouse mean traces
%    This is the most relevant summary if you want to describe Fig. 5j
%    using mean dFF values from the traces rather than peak values.
%
%    For each protocol/state:
%      - one value per mouse = mean dFF during stimulation window [0..Dur]
%      - then group mean ± SEM across mice
% ------------------------------------------------------------
manuscript_trace_summary = table();

for kk = 1:numel(Klist)
    key = char(Klist(kk));

    if ~isKey(PERMOUSE_MEAN_dFF, key)
        continue;
    end

    tok = regexp(key, '(?<Hz>\d+)Hz_(?<Dur>\d+)s_(?<state>\w+)', 'names', 'once');
    if isempty(tok)
        continue;
    end

    Hz       = str2double(tok.Hz);
    Dur      = str2double(tok.Dur);
    stateStr = string(tok.state);

    perMouse = PERMOUSE_MEAN_dFF(key);   % cell array, one mean trace per mouse
    if isempty(perMouse)
        continue;
    end

    stim_mask = (TRIAL_t >= 0) & (TRIAL_t <= Dur);

    mouse_mean_dff_stim = nan(numel(perMouse),1);
    mouse_peak_dff_stim = nan(numel(perMouse),1);   % optional, useful for comparison

    for m = 1:numel(perMouse)
        y = perMouse{m};
        if isempty(y), continue; end

        yy = nan(size(TRIAL_t));
        ncopy = min(numel(y), numel(TRIAL_t));
        yy(1:ncopy) = y(1:ncopy);

        mouse_mean_dff_stim(m) = mean(yy(stim_mask), 'omitnan');
        mouse_peak_dff_stim(m) = max(yy(stim_mask), [], 'omitnan');
    end

    n_mice = sum(isfinite(mouse_mean_dff_stim));

    mean_dff_stim = mean(mouse_mean_dff_stim, 'omitnan');
    sem_dff_stim  = std(mouse_mean_dff_stim, 0, 'omitnan') / sqrt(max(n_mice,1));

    mean_peak_stim = mean(mouse_peak_dff_stim, 'omitnan');
    sem_peak_stim  = std(mouse_peak_dff_stim, 0, 'omitnan') / sqrt(max(sum(isfinite(mouse_peak_dff_stim)),1));

    manuscript_trace_summary = [manuscript_trace_summary; ...
        table(string(key), Hz, Dur, stateStr, n_mice, ...
              mean_dff_stim, sem_dff_stim, ...
              mean_peak_stim, sem_peak_stim, ...
              'VariableNames', {'key','Hz','Dur','State','N_mice', ...
                                'Mean_dFF_during_stim','SEM_dFF_during_stim', ...
                                'Mean_peak_dFF_during_stim','SEM_peak_dFF_during_stim'})];
end

% Sort for readability
if ~isempty(manuscript_trace_summary)
    manuscript_trace_summary = sortrows(manuscript_trace_summary, {'State','Hz','Dur'});
end

% Save table to CSV + MAT
writetable(manuscript_trace_summary, fullfile(out, 'manuscript_trace_summary.csv'));
save(fullfile(out, 'manuscript_trace_summary.mat'), 'manuscript_trace_summary');

disp('Saved manuscript-ready trace summary table.');

% ------------------------------------------------------------
% C) Save the key variables again in a smaller .mat for convenience
% ------------------------------------------------------------
save(fullfile(out, 'KEY_ANALYSIS_VARIABLES.mat'), ...
    'Klist', 'protoTable', 'TRIAL_t', ...
    'PERMOUSE_MEAN_dFF', 'PERMOUSE_MEAN_z', ...
    'COHORT_dFF', 'COHORT_z', ...
    'KEY_TRIALS_dFF', 'KEY_TRIALS_z', ...
    'KEY_FULL_t', 'KEY_FULL_dFF', 'KEY_FULL_z', 'KEY_EVT_T', ...
    'state_mats', 'sigPairs', 'manuscript_trace_summary', ...
    '-v7.3');

disp('Saved key analysis variables.');