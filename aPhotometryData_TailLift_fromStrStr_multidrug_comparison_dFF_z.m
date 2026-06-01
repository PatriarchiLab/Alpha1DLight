%% Tail-lift: compare MULTIPLE drugs — cohort overlays for %dF/F and z
% Select N drug folders (each can contain subfolders with .mat files)
% Robust: skips CRASH/SNAPSHOT mats + skips empty event plots automatically
clear; clc;

%% ===================== USER SETTINGS =====================
pre_event_s   = 15;
event_dur_s   = 60;
post_event_s  = 110;
inj_time_s    = 300;

lp_Hz         = 3;
targetFsTrial = [];        % [] = auto (rounded Fs from first good file)
make_figs     = true;

plot_tmin_full = inj_time_s + 50;   % start plotting after injection

MAXPLOTPTS = 20000;
FIGW = 980; FIGH = 340;

eventCol   = [0.90 0.95 1.00];

% === EVENT AXIS SETTINGS (what you asked) ===
EV_XMIN = -50;   % begin before 0
EV_XMAX = 200;   % end at 200
EV_NY   = 6;     % ~6 y tick labels
EV_SHADE_ALPHA = 0.25;  % event window transparency (keep)
SEM_ALPHA      = 0.30;  % SEM transparency (keep)

%% ===================== SELECT MULTIPLE DRUG FOLDERS =====================

%Select n of drugs and then for each drug one folder e.g."K:\ZACH\In vivo\nLightGh Project\Tail Lift\Data for averaging cohorts\nLightG2.b Different Drugs\nLightG2.b_saline_day1_AllMice"
%for Saline. Then add the name of that drug. It will proceed to the next
ansN = inputdlg({'How many drug groups?'}, 'Multi-drug', [1 40], {'4'});
if isempty(ansN), return; end
nG = round(str2double(ansN{1}));
if ~isfinite(nG) || nG < 2, error('Enter an integer >= 2'); end

roots  = strings(nG,1);
labels = strings(nG,1);
filesG = cell(nG,1);

for g = 1:nG
    roots(g) = string(uigetdir('', sprintf('Select DRUG #%d folder (contains subfolders with .mat files)', g)));
    if roots(g) == "0" || ~isfolder(roots(g)), error('Folder not selected for drug %d', g); end

    a = inputdlg({sprintf('Label for DRUG #%d (used in legend/filenames):', g)}, ...
        'Drug label', [1 60], {sprintf('Drug%d', g)});
    if isempty(a), error('No label provided.'); end
    labels(g) = string(a{1});
    if strlength(labels(g))==0, labels(g) = "Drug"+g; end

    % Find mats recursively
    files = dir(fullfile(roots(g), '**', '*.mat'));
    if isempty(files), error('No .mat files found under: %s', roots(g)); end

    % Skip obvious crash/snapshot/summary mats by name
    bad = contains(lower(string({files.name})), "crash") | ...
          contains(lower(string({files.name})), "snapshot") | ...
          contains(lower(string({files.name})), "cohort") | ...
          contains(lower(string({files.name})), "overlay") | ...
          contains(lower(string({files.name})), "compare");
    files = files(~bad);

    if isempty(files)
        error('All .mat files under "%s" were filtered as crash/snapshot/summary. Check names.', roots(g));
    end

    filesG{g} = files;
    fprintf('%s files found (after filtering): %d\n', labels(g), numel(files));
end

%% ===================== DEFINE COLORS FOR EACH DRUG =====================
drugColors = [
    0.12 0.60 0.24;   % Drug 1 (green)
    0.00 0.45 0.74;   % Drug 2 (blue)
    0.93 0.69 0.13;   % Drug 3 (yellow)
    0.49 0.18 0.56;   % Drug 4 (purple)
    0.85 0.33 0.10;   % Drug 5 (orange)
    0.30 0.75 0.93;   % Drug 6 (cyan)
    0.64 0.08 0.18;   % Drug 7 (dark red)
    0.25 0.25 0.25;   % Drug 8 (gray)
];
if size(drugColors,1) < nG
    extra = lines(nG - size(drugColors,1));
    drugColors = [drugColors; extra];
end
drugColors = drugColors(1:nG,:);

%% ===================== OUTPUT FOLDER =====================
out = fullfile(fileparts(roots(1)), sprintf('COMPARE_MULTI_DRUGS_%s', datestr(now,'yyyy_mm_dd_HHMM')));
if ~isfolder(out), mkdir(out); end

%% ===================== PROCESS ALL GROUPS =====================
params = struct('pre_event_s',pre_event_s,'event_dur_s',event_dur_s,'post_event_s',post_event_s,...
    'inj_time_s',inj_time_s,'lp_Hz',lp_Hz,'targetFsTrial',targetFsTrial,'MAXPLOTPTS',MAXPLOTPTS);

G = cell(nG,1);
for g = 1:nG
    G{g} = process_group(filesG{g}, params, out, labels(g));
end

%% ===================== PLOTS =====================
if make_figs
    plot_full_multi(G, out, plot_tmin_full, FIGW, FIGH, "% \DeltaF/F", ...
        "Cohort full trace: %\DeltaF/F \pm SEM", false, drugColors, SEM_ALPHA);

    plot_full_multi(G, out, plot_tmin_full, FIGW, FIGH, "z-score", ...
        "Cohort full trace: z \pm SEM", true, drugColors, SEM_ALPHA);

    plot_event_multi(G, out, FIGW, FIGH, eventCol, "% \DeltaF/F", ...
        "Event-aligned: %\DeltaF/F \pm SEM", event_dur_s, false, drugColors, ...
        EV_XMIN, EV_XMAX, EV_NY, EV_SHADE_ALPHA, SEM_ALPHA);

    plot_event_multi(G, out, FIGW, FIGH, eventCol, "z-score", ...
        "Event-aligned: z \pm SEM", event_dur_s, true, drugColors, ...
        EV_XMIN, EV_XMAX, EV_NY, EV_SHADE_ALPHA, SEM_ALPHA);
end

disp("Done. Outputs -> " + out);

%% ===================== FUNCTIONS =====================

function G = process_group(files, P, out, tag)
mouseNames = strings(0,1);
FULL_t = {}; FULL_dFF = {}; FULL_z = {};

TRIAL_t = [];
MAVG_dFF = {}; MAVG_z = {};

nFullKept  = 0;
nEventKept = 0;

for i = 1:numel(files)
    fpath = fullfile(files(i).folder, files(i).name);

    nm = lower(string(files(i).name));
    if contains(nm,"crash") || contains(nm,"snapshot") || contains(nm,"cohort") || contains(nm,"overlay") || contains(nm,"compare")
        fprintf('[%s] Skip filtered name: %s\n', tag, files(i).name);
        continue;
    end

    try
        S = load(fpath);
    catch
        fprintf('[%s] Skip load fail: %s\n', tag, files(i).name);
        continue;
    end

    if ~isfield(S,'StrStr')
        fprintf('[%s] Skip no StrStr: %s\n', tag, files(i).name);
        continue;
    end

    fn = fieldnames(S.StrStr);
    if numel(fn) ~= 1
        fprintf('[%s] Skip weird StrStr: %s\n', tag, files(i).name);
        continue;
    end
    F = S.StrStr.(fn{1});

    if ~isfield(F,'x')
        fprintf('[%s] Skip no x: %s\n', tag, files(i).name);
        continue;
    end
    t = F.x(:);

    if     isfield(F,'FunctionalSignal_demodulated_Clean_filtered'), f465 = F.FunctionalSignal_demodulated_Clean_filtered(:);
    elseif isfield(F,'FunctionalSignal_demodulated_Clean'),          f465 = F.FunctionalSignal_demodulated_Clean(:);
    elseif isfield(F,'FunctionalSignal_demodulated'),                f465 = F.FunctionalSignal_demodulated(:);
    else,  fprintf('[%s] Skip no 465: %s\n', tag, files(i).name); continue;
    end

    if     isfield(F,'IsosbesticSignal_demodulated_Clean_filtered'), f405 = F.IsosbesticSignal_demodulated_Clean_filtered(:);
    elseif isfield(F,'IsosbesticSignal_demodulated_Clean'),          f405 = F.IsosbesticSignal_demodulated_Clean(:);
    elseif isfield(F,'IsosbesticSignal_demodulated'),                f405 = F.IsosbesticSignal_demodulated(:);
    else,  fprintf('[%s] Skip no 405: %s\n', tag, files(i).name); continue;
    end

    L = min([numel(t), numel(f465), numel(f405)]);
    if L < 10
        fprintf('[%s] Skip too short: %s\n', tag, files(i).name);
        continue;
    end
    t = t(1:L); f465 = f465(1:L); f405 = f405(1:L);

    dt = diff(t); dt = dt(dt>0 & isfinite(dt));
    if isempty(dt)
        fprintf('[%s] Skip bad t: %s\n', tag, files(i).name);
        continue;
    end
    Fs = 1/median(dt);

    % low-pass
    try
        [b,a] = butter(3, P.lp_Hz/(Fs/2), 'low');
        x465 = filtfilt(b,a,f465);
        x405 = filtfilt(b,a,f405);
    catch
        win = max(3, round(Fs/P.lp_Hz));
        x465 = movmean(f465, win, 'omitnan');
        x405 = movmean(f405, win, 'omitnan');
    end

    % dFF%
    pfit = polyfit(x405, x465, 1);
    Ffit = polyval(pfit, x405);
    dFF_pct = 100*(x465 - Ffit)./Ffit;

    % full z baseline 0..inj_time_s (fallback: first 10%)
    base_mask = (t>=0) & (t<P.inj_time_s);
    if nnz(base_mask) < 5
        base_mask = (1:numel(t)) <= max(5, round(0.1*numel(t)));
    end
    mu0 = mean(dFF_pct(base_mask), 'omitnan');
    sd0 = std(dFF_pct(base_mask), 0, 'omitnan'); sd0 = max(sd0, eps);
    z_full = (dFF_pct - mu0)/sd0;

    nFullKept = nFullKept + 1;
    mouseNames(end+1) = string(fn{1}); %#ok<AGROW>
    FULL_t{end+1}   = t(:).'; %#ok<AGROW>
    FULL_dFF{end+1} = dFF_pct(:).'; %#ok<AGROW>
    FULL_z{end+1}   = z_full(:).'; %#ok<AGROW>

    % events
    idx0_all = [];
    if isfield(F,'Index_Start_Event')
        idx0_all = double(F.Index_Start_Event(:));
        idx0_all = idx0_all(isfinite(idx0_all));
        idx0_all(idx0_all<1)=1; idx0_all(idx0_all>L)=L;
    end

    % make common TRIAL_t once
    if isempty(TRIAL_t)
        if isempty(P.targetFsTrial), Fs_comm = round(Fs); else, Fs_comm = P.targetFsTrial; end
        totT = P.pre_event_s + P.event_dur_s + P.post_event_s;
        Nt = max(2, round(totT*Fs_comm)+1);
        TRIAL_t = linspace(-P.pre_event_s, P.event_dur_s + P.post_event_s, Nt);
    end

    if ~isempty(idx0_all)
        trials_dFF = nan(numel(idx0_all), numel(TRIAL_t));
        trials_z   = nan(numel(idx0_all), numel(TRIAL_t));

        for e = 1:numel(idx0_all)
            idx0 = round(idx0_all(e));
            i1 = max(1, round(idx0 - P.pre_event_s*Fs));
            i2 = min(L, round(idx0 + (P.event_dur_s+P.post_event_s)*Fs));
            idx = i1:i2;
            rel_t = (idx - idx0)/Fs;

            y = dFF_pct(idx);

            pmask = (rel_t>=-P.pre_event_s) & (rel_t<0);
            if nnz(pmask) < 3
                continue;
            end

            mu = mean(y(pmask),'omitnan');
            sd = std(y(pmask),0,'omitnan'); sd = max(sd, eps);

            y0 = y - mu;
            zt = (y - mu)/sd;

            trials_dFF(e,:) = interp1(rel_t, y0, TRIAL_t, 'linear', 'extrap');
            trials_z(e,:)   = interp1(rel_t, zt, TRIAL_t, 'linear', 'extrap');
        end

        m1 = mean(trials_dFF,1,'omitnan');
        m2 = mean(trials_z,1,'omitnan');

        if nnz(isfinite(m1)) >= 2 && nnz(isfinite(m2)) >= 2
            nEventKept = nEventKept + 1;
            MAVG_dFF{end+1} = m1; %#ok<AGROW>
            MAVG_z{end+1}   = m2; %#ok<AGROW>
        else
            fprintf('[%s] Event trials invalid/empty (kept for full only): %s\n', tag, files(i).name);
        end
    end
end

% cohort alignment grid (full trace)
tCoh = [];
D = []; Z = [];

if ~isempty(FULL_t)
    t_st = nan(numel(FULL_t),1); t_en = nan(numel(FULL_t),1); dts = nan(numel(FULL_t),1);
    for ii=1:numel(FULL_t)
        xi = FULL_t{ii};
        if numel(xi)>=2
            t_st(ii)=xi(1); t_en(ii)=xi(end);
            dd=diff(xi); dd=dd(isfinite(dd)&dd>0);
            if ~isempty(dd), dts(ii)=median(dd); end
        end
    end
    t_min = max(t_st(isfinite(t_st)));
    t_max = min(t_en(isfinite(t_en)));
    dts = dts(isfinite(dts)&dts>0);

    if ~isempty(dts) && isfinite(t_min) && isfinite(t_max) && t_max>t_min
        dtMed = median(dts);
        tCoh = t_min:dtMed:t_max;

        nM = numel(FULL_t);
        D = nan(nM, numel(tCoh));
        Z = nan(nM, numel(tCoh));
        for ii=1:nM
            D(ii,:) = interp1(FULL_t{ii}, FULL_dFF{ii}, tCoh, 'linear', 'extrap');
            Z(ii,:) = interp1(FULL_t{ii}, FULL_z{ii},   tCoh, 'linear', 'extrap');
        end
    end
end

G = struct();
G.tag = tag;
G.mouseNames = mouseNames;
G.TRIAL_t = TRIAL_t;
G.tCoh = tCoh;
G.D = D; G.Z = Z;

if ~isempty(D)
    nn = sum(isfinite(D),1);
    G.dff_mean = mean(D,1,'omitnan');
    G.dff_sem  = std(D,0,1,'omitnan')./sqrt(max(nn,1));
else
    G.dff_mean = []; G.dff_sem = [];
end

if ~isempty(Z)
    nn = sum(isfinite(Z),1);
    G.z_mean = mean(Z,1,'omitnan');
    G.z_sem  = std(Z,0,1,'omitnan')./sqrt(max(nn,1));
else
    G.z_mean = []; G.z_sem = [];
end

if isempty(MAVG_dFF)
    G.ev_dff_mean = [];
    G.ev_dff_sem  = [];
    G.ev_z_mean   = [];
    G.ev_z_sem    = [];
    G.mouse_event_dff = [];
    G.mouse_event_z   = [];
else
    Dm = vertcat(MAVG_dFF{:});
    Zm = vertcat(MAVG_z{:});

    G.mouse_event_dff = Dm;   % mice x time
    G.mouse_event_z   = Zm;   % mice x time

    G.ev_dff_mean = mean(Dm,1,'omitnan');
    G.ev_dff_sem  = std(Dm,0,1,'omitnan')./sqrt(max(sum(isfinite(Dm),1),1));
    G.ev_z_mean   = mean(Zm,1,'omitnan');
    G.ev_z_sem    = std(Zm,0,1,'omitnan')./sqrt(max(sum(isfinite(Zm),1),1));
end

% ---------- Save CSVs (mean ± SEM) ----------
try
    if ~isempty(G.tCoh) && ~isempty(G.dff_mean)
        writetable(table(G.tCoh(:), G.dff_mean(:), G.dff_sem(:), ...
            'VariableNames',{'time_s','mean','sem'}), fullfile(out, tag+"_fulltrace_dFF.csv"));
    end
    if ~isempty(G.tCoh) && ~isempty(G.z_mean)
        writetable(table(G.tCoh(:), G.z_mean(:), G.z_sem(:), ...
            'VariableNames',{'time_s','mean','sem'}), fullfile(out, tag+"_fulltrace_z.csv"));
    end
    if ~isempty(G.TRIAL_t) && ~isempty(G.ev_dff_mean)
        writetable(table(G.TRIAL_t(:), G.ev_dff_mean(:), G.ev_dff_sem(:), ...
            'VariableNames',{'time_s','mean','sem'}), fullfile(out, tag+"_events_dFF.csv"));
    end
    if ~isempty(G.TRIAL_t) && ~isempty(G.ev_z_mean)
        writetable(table(G.TRIAL_t(:), G.ev_z_mean(:), G.ev_z_sem(:), ...
            'VariableNames',{'time_s','mean','sem'}), fullfile(out, tag+"_events_z.csv"));
    end
catch ME
    warning('[%s] CSV saving failed: %s', tag, ME.message);
end

fprintf('[%s] full kept: %d | event kept: %d\n', tag, nFullKept, nEventKept);
end

function plot_full_multi(G, out, plot_tmin_full, FIGW, FIGH, ylab, ttl, isZ, drugColors, semAlpha)
nG = numel(G);

ok = false(nG,1);
for k=1:nG
    if isZ
        ok(k) = ~isempty(G{k}.tCoh) && ~isempty(G{k}.z_mean);
    else
        ok(k) = ~isempty(G{k}.tCoh) && ~isempty(G{k}.dff_mean);
    end
end
if nnz(ok) < 2
    warning("Not enough groups with valid full-trace data to plot (%s).", ttl);
    return;
end

t_min = -inf; t_max = inf; dts = [];
for k=1:nG
    if ~ok(k), continue; end
    t = G{k}.tCoh;
    t_min = max(t_min, max(t(1), plot_tmin_full));
    t_max = min(t_max, t(end));
    dts(end+1) = median(diff(t)); %#ok<AGROW>
end
if t_max <= t_min
    warning("No overlapping time across drugs after plot_tmin_full (%s).", ttl);
    return;
end
dt = max(dts);
tC = t_min:dt:t_max;

fig=figure('Color','w','Units','pixels','Position',[100 100 FIGW FIGH],'Renderer','opengl'); hold on
hs = gobjects(0); labs = {};
col = drugColors(1:nG,:);
allY = [];

for k=1:nG
    if ~ok(k), continue; end
    t = G{k}.tCoh;

    if isZ
        y = interp1(t, G{k}.z_mean, tC, 'linear', 'extrap');
        e = interp1(t, G{k}.z_sem,  tC, 'linear', 'extrap');
    else
        y = interp1(t, G{k}.dff_mean, tC, 'linear', 'extrap');
        e = interp1(t, G{k}.dff_sem,  tC, 'linear', 'extrap');
    end

    n = numel(tC);
    idx = 1:n; if n > 20000, idx = round(linspace(1,n,20000)); end
    tP=tC(idx); yP=y(idx); eP=e(idx);

    if nnz(isfinite(yP)) < 2, continue; end

    semband(gca, tP, yP-eP, yP+eP, min(1, col(k,:)+0.6), 1500, semAlpha);
    h = plot(tP, yP, 'LineWidth', 2.0, 'Color', col(k,:));

    hs(end+1)=h; %#ok<AGROW>
    labs{end+1}=char(G{k}.tag); %#ok<AGROW>

    allY = [allY; (yP(:)-eP(:)); (yP(:)+eP(:))]; %#ok<AGROW>
end

allY = allY(isfinite(allY));
if numel(allY) >= 2
    yl = [min(allY) max(allY)];
    if yl(1)==yl(2), yl=yl+[-1 1]; end
    pad = 0.05*(yl(2)-yl(1)+eps);
    ylim([yl(1)-pad yl(2)+pad]);
end

xlim([tC(1) tC(end)]);
xlabel('Time (s)'); ylabel(ylab); grid off; box off
title(ttl, 'Interpreter','none');
legend(hs, labs, 'Location','best'); legend boxoff

if isZ, suf="z"; else, suf="dFF"; end
savefig(fig, fullfile(out, "MULTI_full_"+suf+".fig"));
exportgraphics(fig, fullfile(out, "MULTI_full_"+suf+".pdf"), 'ContentType','vector');
close(fig);
end

function plot_event_multi(G, out, FIGW, FIGH, eventCol, ylab, ttl, event_dur_s, isZ, drugColors, xMin, xMax, nY, shadeAlpha, semAlpha)

nG = numel(G);

ok = false(nG,1);
for k=1:nG
    if isZ
        ok(k) = ~isempty(G{k}.TRIAL_t) && ~isempty(G{k}.ev_z_mean) && nnz(isfinite(G{k}.ev_z_mean)) >= 2;
    else
        ok(k) = ~isempty(G{k}.TRIAL_t) && ~isempty(G{k}.ev_dff_mean) && nnz(isfinite(G{k}.ev_dff_mean)) >= 2;
    end
end
if nnz(ok) < 2
    warning("Not enough groups with valid event-aligned data to plot (%s).", ttl);
    return;
end

tAll  = G{find(ok,1)}.TRIAL_t(:).';
maskX = (tAll >= xMin) & (tAll <= xMax);
t     = tAll(maskX);

fig = figure('Color','w','Units','pixels','Position',[100 100 FIGW FIGH],'Renderer','opengl');
ax = gca;
hold(ax,'on');

col  = drugColors(1:nG,:);
hs   = gobjects(0);
labs = {};
allY = [];

% --- plot each drug (SEM + line) ---
for k = 1:nG
    if ~ok(k), continue; end

    if isZ
        yAll = G{k}.ev_z_mean;  eAll = G{k}.ev_z_sem;
    else
        yAll = G{k}.ev_dff_mean; eAll = G{k}.ev_dff_sem;
    end

    y = yAll(maskX);
    e = eAll(maskX);
    if nnz(isfinite(y)) < 2, continue; end

    n = numel(t);
    idx = 1:n;
    if n > 20000, idx = round(linspace(1,n,20000)); end

    tP = t(idx); yP = y(idx); eP = e(idx);
    lo = yP - eP;
    hi = yP + eP;

    semband(ax, tP, lo, hi, min(1,col(k,:)+0.6), 1500, semAlpha);
    h = plot(ax, tP, yP, 'Color', col(k,:), 'LineWidth', 2.0);

    hs(end+1)   = h; %#ok<AGROW>
    labs{end+1} = char(G{k}.tag); %#ok<AGROW>
    allY = [allY; lo(:); hi(:)]; %#ok<AGROW>
end

% allY = allY(isfinite(allY));
% if numel(allY) < 2
%     warning("Event plot ended up empty after filtering (%s).", ttl);
%     close(fig);
%     return;
% end
% 
% % --- limits first ---
% % yl = [min(allY) max(allY)];
% % if yl(1)==yl(2), yl = yl + [-1 1]; end
% % pad = 0.05 * range(yl);
% % ylim(ax, [yl(1)-pad yl(2)+pad]);
% % xlim(ax, [xMin xMax]);
% 
% % =================== EVENT SHADE (THIS IS THE FIX) ===================
% % MUST be a REAL rectangle: Y = [yMin yMax yMax yMin]
% ylp = ylim(ax);
% pEvt = patch(ax, [0 0 event_dur_s event_dur_s], ...
%                 [ylp(1) ylp(2) ylp(2) ylp(1)], ...
%                 eventCol, 'EdgeColor','none', 'FaceAlpha', shadeAlpha);
% uistack(pEvt,'bottom');   % behind everything
% =====================================================================
% =================== AXIS LIMITS (SET FIRST) ===================
xlim(ax, [xMin xMax]);

if ~isZ
    % %dF/F ONLY
    ylim(ax, [-1 9]);
    yticks(ax, -1:2:9);
    ytickformat(ax, '%.0f');
else
    % z-score: keep auto scaling
    yl = [min(allY) max(allY)];
    if yl(1)==yl(2), yl = yl + [-1 1]; end
    pad = 0.05 * range(yl);
    ylim(ax, [yl(1)-pad yl(2)+pad]);

    yl2 = ylim(ax);
    yticks(ax, linspace(yl2(1), yl2(2), nY));
    ytickformat(ax, '%.0f');
end

% =================== EVENT SHADE (AFTER ylim!) ===================
ylp = ylim(ax);
pEvt = patch(ax, [0 0 event_dur_s event_dur_s], ...
                [ylp(1) ylp(2) ylp(2) ylp(1)], ...
                eventCol, 'EdgeColor','none', 'FaceAlpha', shadeAlpha);
uistack(pEvt,'bottom');
% ===============================================================

% y ticks: fewer + integer labels
% yl2 = ylim(ax);
% yticks(ax, linspace(yl2(1), yl2(2), nY));
% ytickformat(ax, '%.0f');
% --- FORCE Y AXIS ---
ylim(ax, [-1 9]);
yticks(ax, -1:2:9);
ytickformat(ax, '%.0f');

xlabel(ax, 'Time (s)');
ylabel(ax, ylab);
grid(ax, 'off'); box(ax, 'off');
title(ax, ttl, 'Interpreter','none');
legend(ax, hs, labs, 'Location','best'); legend boxoff

if isZ, suf="z"; else, suf="dFF"; end
savefig(fig, fullfile(out, "MULTI_events_"+suf+".fig"));
exportgraphics(fig, fullfile(out, "MULTI_events_"+suf+".pdf"), 'ContentType','vector');
close(fig);

end

function h = semband(ax, x, lo, hi, faceColor, Nmax, alphaVal)
% SEM band with transparency, Illustrator-stable: sorted+unique x, downsampled polygon
if nargin < 6 || isempty(Nmax), Nmax = 1500; end
if nargin < 5 || isempty(faceColor), faceColor = [0.9 0.9 0.9]; end
if nargin < 7 || isempty(alphaVal), alphaVal = 0.30; end

x  = x(:)'; lo = lo(:)'; hi = hi(:)';
m = isfinite(x) & isfinite(lo) & isfinite(hi);
x = x(m); lo = lo(m); hi = hi(m);

if numel(x) < 2
    h = gobjects(0);
    return;
end

[x, sidx] = sort(x, 'ascend');
lo = lo(sidx); hi = hi(sidx);

[x, uidx] = unique(x, 'stable');
lo = lo(uidx); hi = hi(uidx);

swap = hi < lo;
tmp = lo(swap); lo(swap) = hi(swap); hi(swap) = tmp;

if numel(x) > Nmax
    qi = round(linspace(1, numel(x), Nmax));
    x = x(qi); lo = lo(qi); hi = hi(qi);
end

X = [x fliplr(x)];
Y = [lo fliplr(hi)];

h = patch(ax, X, Y, faceColor, 'EdgeColor','none', 'FaceAlpha', alphaVal);
end

%% ===== 10) SAVE WORKSPACE + MANUSCRIPT-READY EVENT SUMMARIES =====

% ------------------------------------------------------------
% A) Save full workspace
% ------------------------------------------------------------
save(fullfile(out, 'ALL_tail_lift_workspace.mat'), '-v7.3');
disp('Saved full workspace.');

% ------------------------------------------------------------
% B) Build manuscript-ready event summary table
%    Metric reported in text:
%    mean %dF/F during tail-lift window (0 to event_dur_s),
%    computed per mouse, then summarized as mean ± SEM across mice
% ------------------------------------------------------------
manuscript_event_summary = table();

for g = 1:numel(G)
    if isempty(G{g}.TRIAL_t) || ~isfield(G{g}, 'mouse_event_dff') || isempty(G{g}.mouse_event_dff)
        continue;
    end

    t  = G{g}.TRIAL_t(:)';
    Dm = G{g}.mouse_event_dff;   % mice x time
    Zm = G{g}.mouse_event_z;     % mice x time (optional)

    event_mask = (t >= 0) & (t <= event_dur_s);

    % Per-mouse mean and peak during event
    mouse_mean_dff = mean(Dm(:, event_mask), 2, 'omitnan');
    mouse_peak_dff = max(Dm(:, event_mask), [], 2, 'omitnan');

    mouse_mean_z = mean(Zm(:, event_mask), 2, 'omitnan');
    mouse_peak_z = max(Zm(:, event_mask), [], 2, 'omitnan');

    n_mice = sum(isfinite(mouse_mean_dff));

    mean_dff = mean(mouse_mean_dff, 'omitnan');
    sem_dff  = std(mouse_mean_dff, 0, 'omitnan') / sqrt(max(n_mice,1));

    mean_peak_dff = mean(mouse_peak_dff, 'omitnan');
    sem_peak_dff  = std(mouse_peak_dff, 0, 'omitnan') / sqrt(max(sum(isfinite(mouse_peak_dff)),1));

    mean_z = mean(mouse_mean_z, 'omitnan');
    sem_z  = std(mouse_mean_z, 0, 'omitnan') / sqrt(max(sum(isfinite(mouse_mean_z)),1));

    mean_peak_z = mean(mouse_peak_z, 'omitnan');
    sem_peak_z  = std(mouse_peak_z, 0, 'omitnan') / sqrt(max(sum(isfinite(mouse_peak_z)),1));

    manuscript_event_summary = [manuscript_event_summary; ...
        table(string(G{g}.tag), n_mice, ...
              mean_dff, sem_dff, mean_peak_dff, sem_peak_dff, ...
              mean_z, sem_z, mean_peak_z, sem_peak_z, ...
              'VariableNames', {'Drug','N_mice', ...
                                'Mean_dFF_during_event','SEM_dFF_during_event', ...
                                'Mean_peak_dFF_during_event','SEM_peak_dFF_during_event', ...
                                'Mean_z_during_event','SEM_z_during_event', ...
                                'Mean_peak_z_during_event','SEM_peak_z_during_event'})];
end

writetable(manuscript_event_summary, fullfile(out, 'manuscript_event_summary.csv'));
save(fullfile(out, 'manuscript_event_summary.mat'), 'manuscript_event_summary');

disp('Saved manuscript-ready event summary table.');

% ------------------------------------------------------------
% C) Save key variables only
% ------------------------------------------------------------
save(fullfile(out, 'KEY_TAIL_LIFT_VARIABLES.mat'), ...
    'G', 'labels', 'roots', 'filesG', ...
    'pre_event_s', 'event_dur_s', 'post_event_s', 'inj_time_s', ...
    'manuscript_event_summary', ...
    '-v7.3');

disp('Saved key analysis variables.');