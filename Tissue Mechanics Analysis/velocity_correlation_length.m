%% Velocity correlation length from PIVLab vectors
% Input : a PIVLab .mat file (File > Save > "Save session" or "Export > MAT file"),
%         which holds one cell per frame pair: x, y, u_original, v_original
%         (and, if you ran the filters, u_filtered, v_filtered, typevector_original).
% Output: <name>_corrlength_per_frame.csv   one correlation length per frame
%         <name>_corrcurve_per_frame.csv    the correlation curve of every frame
%         <name>_corrlength.mat             the same numbers as MATLAB variables
%
% Method (per frame):
%   1. Subtract the mean velocity of the frame (removes whole-field drift).
%   2. Spatial autocorrelation of the velocity vectors,
%        C(dr) = < du(r).du(r+dr) + dv(r).dv(r+dr) >,
%      computed by FFT on a zero-padded field. Masked / NaN vectors are left out:
%      each lag is divided by the number of valid vector pairs at that lag.
%   3. Average over direction in rings one vector spacing wide; divide by C(0).
%   4. Fit C(r) = exp(-r/xi) to the points before the first zero crossing.
%      xi is the correlation length.
%
% Needs base MATLAB only (written for R2019b; no toolboxes).

clear; clc;

%% ------------------------------ settings ---------------------------------
matFile     = 'PIVlab_session.mat';  % PIVLab file to analyse
umPerUnit   = 0.863;    % um per unit of x,y. Uncalibrated PIVLab export: um per pixel.
                        % If you calibrated in PIVLab, x,y are in metres: use 1e6.
useFiltered = true;     % true: use u_filtered/v_filtered when they exist
xName = ''; yName = ''; uName = ''; vName = '';   % leave '' for the PIVLab names,
                        % or type your own variable names, e.g. uName = 'u_epi';
frames      = [];       % [] = all frames, or e.g. 1:20
minPairs    = 50;       % a lag is used only if at least this many vector pairs have it
maxLagFrac  = 0.5;      % rings out to this fraction of the shorter side of the field
makePlot    = true;

%% ------------------------------ load --------------------------------------
S = load(matFile);
[x, y, u, v, tv, used] = pickVectors(S, xName, yName, uName, vName, useFiltered);
fprintf('Using %s and %s from %s\n', used{1}, used{2}, matFile);
nF = numel(u);
if isempty(frames), frames = 1:nF; end

xi_um   = nan(nF, 1);    % correlation length
rZero   = nan(nF, 1);    % distance of the first zero crossing (NaN = none)
nPts    = nan(nF, 1);    % points used in the fit
nValid  = nan(nF, 1);    % valid vectors in the frame
curves  = cell(nF, 1);   % [r_um, C] per frame

%% ------------------------------ per frame ---------------------------------
for k = frames
    if k > nF || isempty(u{k}), continue; end
    U = double(u{k}); V = double(v{k});
    if ~isempty(tv) && numel(tv) >= k && isequal(size(tv{k}), size(U))
        bad = tv{k} == 0;                 % PIVLab: typevector 0 = masked
        U(bad) = NaN; V(bad) = NaN;
    end
    X = double(pickFrame(x, k)); Y = double(pickFrame(y, k));
    dx = abs(median(diff(X(1, :)))) * umPerUnit;   % vector spacing, um
    dy = abs(median(diff(Y(:, 1)))) * umPerUnit;
    nValid(k) = nnz(isfinite(U) & isfinite(V));
    if nValid(k) < 2 * minPairs, continue; end

    [r, C] = radialAutocorr(U, V, dx, dy, minPairs, maxLagFrac);
    [xi_um(k), rZero(k), nPts(k)] = fitExponential(r, C);
    curves{k} = [r(:), C(:)];
end

%% ------------------------------ save --------------------------------------
[p, name] = fileparts(matFile);
base = fullfile(p, name);

fid = fopen([base '_corrlength_per_frame.csv'], 'w');
fprintf(fid, 'frame,correlation_length_um,first_zero_crossing_um,points_in_fit,valid_vectors\n');
for k = frames
    fprintf(fid, '%d,%.4f,%.4f,%d,%d\n', k, xi_um(k), rZero(k), nPts(k), nValid(k));
end
fclose(fid);

fid = fopen([base '_corrcurve_per_frame.csv'], 'w');
fprintf(fid, 'frame,distance_um,correlation\n');
for k = frames
    if isempty(curves{k}), continue; end
    fprintf(fid, '%d,%.4f,%.6f\n', [k * ones(size(curves{k}, 1), 1), curves{k}]');
end
fclose(fid);

save([base '_corrlength.mat'], 'xi_um', 'rZero', 'nPts', 'nValid', 'curves', ...
     'matFile', 'umPerUnit', 'minPairs', 'maxLagFrac', 'used');

good = isfinite(xi_um);
fprintf('%d of %d frames fitted. Correlation length: mean %.1f um, median %.1f um, s.e.m. %.1f um\n', ...
        nnz(good), numel(frames), mean(xi_um(good)), median(xi_um(good)), ...
        std(xi_um(good)) / sqrt(max(nnz(good), 1)));

%% ------------------------------ plot --------------------------------------
if makePlot
    figure('Color', 'w');
    subplot(1, 2, 1); hold on;
    for k = frames
        if ~isempty(curves{k}), plot(curves{k}(:, 1), curves{k}(:, 2), 'Color', [0.7 0.7 0.7]); end
    end
    rr = linspace(0, max(cellfun(@(c) max([c(:, 1); 0]), curves(~cellfun(@isempty, curves)))), 200);
    plot(rr, exp(-rr / median(xi_um(good))), 'k', 'LineWidth', 1.5);
    plot(rr, 0 * rr, 'k:');
    xlabel('Distance (\mum)'); ylabel('Velocity correlation'); ylim([-0.3 1]);
    title('Each frame (grey), exp(-r/median \xi) (black)');
    subplot(1, 2, 2);
    plot(frames, xi_um(frames), 'o-k');
    xlabel('Frame'); ylabel('Correlation length (\mum)');
end

%% ============================ local functions =============================
function [r, C] = radialAutocorr(U, V, dx, dy, minPairs, maxLagFrac)
% Direction-averaged, normalised autocorrelation of the velocity fluctuations.
    ok = isfinite(U) & isfinite(V);
    U = U - mean(U(ok)); V = V - mean(V(ok));      % remove mean velocity
    U(~ok) = 0; V(~ok) = 0;
    [ny, nx] = size(U);

    % zero-padding to twice the size keeps opposite edges from wrapping onto each other
    FU = fft2(U, 2 * ny, 2 * nx); FV = fft2(V, 2 * ny, 2 * nx);
    FM = fft2(double(ok), 2 * ny, 2 * nx);
    num = fftshift(real(ifft2(abs(FU) .^ 2 + abs(FV) .^ 2)));   % sum of du.du + dv.dv
    cnt = fftshift(round(real(ifft2(abs(FM) .^ 2))));           % number of valid pairs

    [LX, LY] = meshgrid((-nx:nx - 1) * dx, (-ny:ny - 1) * dy);  % lag of every element
    R = hypot(LX, LY);
    c0 = num(ny + 1, nx + 1) / cnt(ny + 1, nx + 1);             % zero lag = variance

    dr   = (dx + dy) / 2;                                       % ring width
    rMax = maxLagFrac * min(nx * dx, ny * dy);
    use  = cnt >= minPairs & R <= rMax;
    bin  = round(R(use) / dr) + 1;                              % ring 1 is r = 0
    sNum = accumarray(bin, num(use));
    sCnt = accumarray(bin, cnt(use));
    sR   = accumarray(bin, R(use) .* cnt(use));
    keep = sCnt > 0;
    C = sNum(keep) ./ sCnt(keep) / c0;                          % pair-weighted ring mean
    r = sR(keep) ./ sCnt(keep);
end

function [xi, rZero, nPts] = fitExponential(r, C)
% Least-squares fit of exp(-r/xi) to the points before the first zero crossing.
    xi = NaN; rZero = NaN;
    iz = find(C <= 0, 1, 'first');
    if isempty(iz)
        last = numel(C);
    else
        last = iz - 1;
        % zero crossing by linear interpolation between the two neighbouring points
        rZero = r(iz - 1) + (r(iz) - r(iz - 1)) * C(iz - 1) / (C(iz - 1) - C(iz));
    end
    nPts = last;
    if last < 3, return; end                    % too few points to fit
    rf = r(1:last); Cf = C(1:last);
    upper = 100 * max(r);
    xi = fminbnd(@(L) sum((Cf - exp(-rf / L)) .^ 2), (r(2) - r(1)) / 20, upper);
    if xi > 0.99 * upper, xi = NaN; end         % no decay within the field
end

function [x, y, u, v, tv, used] = pickVectors(S, xName, yName, uName, vName, useFiltered)
% Finds the vector variables of a PIVLab file and returns them as cell arrays.
    if isempty(xName), xName = 'x'; end
    if isempty(yName), yName = 'y'; end
    if isempty(uName)
        uName = 'u_original'; vName = 'v_original';
        if useFiltered && isfield(S, 'u_filtered') && hasData(S.u_filtered)
            uName = 'u_filtered'; vName = 'v_filtered';
        end
    end
    need = {xName, yName, uName, vName};
    for i = 1:4
        if ~isfield(S, need{i})
            error('Variable "%s" is not in the file. Variables found: %s', ...
                  need{i}, strjoin(fieldnames(S)', ', '));
        end
    end
    x = toCell(S.(xName)); y = toCell(S.(yName));
    u = toCell(S.(uName)); v = toCell(S.(vName));
    tv = [];
    if isfield(S, 'typevector_original'), tv = toCell(S.typevector_original); end
    if strcmp(uName, 'u_filtered')          % frames the filters never touched are empty
        uo = toCell(S.u_original); vo = toCell(S.v_original);
        for k = 1:numel(u)
            if isempty(u{k}) && numel(uo) >= k, u{k} = uo{k}; v{k} = vo{k}; end
        end
    end
    used = {uName, vName};
end

function c = toCell(a)
% cell array (one cell per frame) from a cell array or a rows x cols x frames array
    if iscell(a)
        c = a(:);
    else
        c = squeeze(num2cell(a, [1 2]));
    end
end

function tf = hasData(a)
    if iscell(a), tf = any(~cellfun(@isempty, a(:))); else, tf = ~isempty(a); end
end

function A = pickFrame(c, k)
% x and y are the same for every frame; some files store them once
    if numel(c) >= k && ~isempty(c{k}), A = c{k}; else, A = c{find(~cellfun(@isempty, c), 1)}; end
end
