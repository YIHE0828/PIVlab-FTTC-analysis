%% PIVlab_FTTC_batch_continuous.m
% Batch FTTC analysis of PIVlab displacement fields with paired cell masks.
%
% Main features
%   1) Select multiple PIVlab MAT files in one run.
%   2) Automatically pair each MAT file with a TIFF mask by sample name.
%      If a unique match is unavailable, the script asks for that mask.
%   3) Perform FTTC on the original PIV grid.
%   4) Interpolate ONLY the displayed traction map onto a finer grid so that
%      the heatmap looks continuous. Numerical statistics are not smoothed or
%      recalculated from the interpolated display.
%   5) Overlay traction-direction arrows on the separate masked heatmap.
%   6) Save one combined batch-summary CSV (one row per sample); individual
%      per-sample summary CSV files are not generated.
%
% Recommended naming
%   Sample01.mat  <->  Sample01_mask_65px.tif
%
% Requirements
%   - PIVlab MAT files exported without spatial calibration (pixel units).
%   - Each mask has the same pixel canvas/crop as its corresponding bead image.
%   - White/non-zero mask pixels mark the region to analyse.
%   - MATLAB R2016b or newer (local functions at the end of a script).

clear;
clc;
close all;

%% ======================= USER SETTINGS ================================

p = struct();
p.pixel_size_um       = 0.0957;      % microscope calibration [um/pixel]
p.young_modulus_Pa    = 4000;        % gel Young's modulus [Pa]
p.poisson_ratio       = 0.48;

% Tikhonov convention:
%   T_hat = (G'*G + lambda^2 I)^(-1) G' U_hat
% lambda has units of m/Pa and is not numerically interchangeable with the
% "lambda_2 E^2 [pixel^2]" value in Easy-to-use TFM.
p.lambda_m_per_Pa     = 1.0e-9;

p.frame_index         = 1;
p.piv_field           = 'filtered';  % 'filtered', 'smoothed', or 'original'

% Recommended PIVlab image order:
% A = stressed beads; B = relaxed/reference beads.
p.piv_direction       = 'stressed_to_reference';
% Alternative: 'reference_to_stressed'

p.mask_inside_is_white    = true;
p.subtract_bg_translation = true;
p.padding_factor          = 2;
p.quiver_stride           = 2;
p.quiver_scale            = 1.1;     % display-only arrow scaling
p.quiver_line_width       = 0.8;

% Heatmap display settings. These affect figures only, not FTTC statistics.
p.display_upsample_factor = 6;       % 6x denser display grid
p.display_interp_method   = 'linear';% continuous and avoids cubic overshoot
p.traction_color_limits_Pa = [0 100];

% Batch figures are saved without opening many visible windows.
p.figure_visibility       = 'off';
p.close_figures_after_save = true;

%% ======================== SELECT INPUTS ================================

[mat_names, mat_dir] = uigetfile( ...
    {'*.mat', 'PIVlab MAT files (*.mat)'}, ...
    'Select one or more PIVlab MAT files', ...
    'MultiSelect', 'on');

if isequal(mat_names, 0)
    error('No PIVlab MAT files were selected.');
end
if ischar(mat_names)
    mat_names = {mat_names};
end
mat_names = sort(mat_names);

mask_dir = uigetdir(mat_dir, 'Select the folder containing TIFF masks');
if isequal(mask_dir, 0)
    error('No mask folder was selected.');
end

mask_files = list_tiff_masks(mask_dir);
if isempty(mask_files)
    error('The selected mask folder contains no .tif or .tiff files.');
end

output_dir = fullfile(mat_dir, 'FTTC_batch_results');
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

fprintf('\nSelected %d PIVlab MAT file(s).\n', numel(mat_names));
fprintf('Mask folder: %s\n', mask_dir);
fprintf('Output folder: %s\n\n', output_dir);

%% ========================== BATCH LOOP ================================

batch_summary = table();
mask_used = false(1, numel(mask_files));

failed_samples = {};
failed_mat_files = {};
failed_messages = {};

success_count = 0;

for k = 1:numel(mat_names)
    mat_name = mat_names{k};
    mat_path = fullfile(mat_dir, mat_name);
    [~, sample_name, ~] = fileparts(mat_name);

    fprintf('============================================================\n');
    fprintf('[%d/%d] Processing: %s\n', k, numel(mat_names), mat_name);

    [mask_path, mask_index, match_method] = find_matching_mask( ...
        mat_name, mask_dir, mask_files, mask_used);

    if isempty(mask_path)
        [manual_name, manual_dir] = uigetfile( ...
            {'*.tif;*.tiff', 'TIFF masks (*.tif, *.tiff)'}, ...
            ['Select the mask corresponding to ' mat_name], ...
            mask_dir);

        if isequal(manual_name, 0)
            failed_samples{end+1} = sample_name; %#ok<SAGROW>
            failed_mat_files{end+1} = mat_name; %#ok<SAGROW>
            failed_messages{end+1} = 'No corresponding mask was selected.'; %#ok<SAGROW>
            fprintf('Skipped: no mask was selected.\n');
            continue;
        end

        mask_path = fullfile(manual_dir, manual_name);
        match_method = 'manual';
    else
        mask_used(mask_index) = true;
    end

    [~, mask_name, mask_ext] = fileparts(mask_path);
    mask_file_name = [mask_name mask_ext];
    fprintf('Mask: %s (%s match)\n', mask_file_name, match_method);

    try
        [sample_summary, result] = process_one_pair( ...
            mat_path, mask_path, output_dir, p);

        metadata = table( ...
            {sample_name}, {mat_name}, {mask_file_name}, {match_method}, ...
            'VariableNames', {'Sample', 'PIVFile', 'MaskFile', 'MaskMatch'});
        % Put the requested Mean/RMS columns directly after the sample name;
        % retain the remaining metrics and source-file metadata in the same
        % single combined table.
        sample_row = [metadata(:, 1) sample_summary metadata(:, 2:end)];

        if isempty(batch_summary)
            batch_summary = sample_row;
        else
            batch_summary = [batch_summary; sample_row]; %#ok<AGROW>
        end

        success_count = success_count + 1;
        fprintf('Completed: mask mean traction = %.3f Pa\n', ...
                result.summary.MaskMeanTraction_Pa);

    catch ME
        failed_samples{end+1} = sample_name; %#ok<SAGROW>
        failed_mat_files{end+1} = mat_name; %#ok<SAGROW>
        failed_messages{end+1} = ME.message; %#ok<SAGROW>
        fprintf(2, 'FAILED: %s\n', ME.message);
    end
end

%% ======================== SAVE BATCH TABLES ============================

batch_summary_path = fullfile(output_dir, ...
    'All_samples_FTTC_mean_RMS_summary.csv');
if ~isempty(batch_summary)
    writetable(batch_summary, batch_summary_path);
else
    batch_summary_path = '';
end

failure_path = '';
if ~isempty(failed_samples)
    failure_table = table( ...
        failed_samples(:), failed_mat_files(:), failed_messages(:), ...
        'VariableNames', {'Sample', 'PIVFile', 'Error'});
    failure_path = fullfile(output_dir, 'Batch_FTTC_failures.csv');
    writetable(failure_table, failure_path);
end

fprintf('\n==================== BATCH FINISHED ====================\n');
fprintf('Successful samples: %d\n', success_count);
fprintf('Failed/skipped samples: %d\n', numel(failed_samples));
if ~isempty(batch_summary_path)
    fprintf('Combined mean/RMS summary: %s\n', batch_summary_path);
end
if ~isempty(failure_path)
    fprintf('Failure log: %s\n', failure_path);
end

message = sprintf(['Successful samples: %d\nFailed/skipped samples: %d\n\n', ...
                   'Output folder:\n%s'], ...
                   success_count, numel(failed_samples), output_dir);
msgbox(message, 'Batch FTTC finished');

%% =========================== LOCAL FUNCTIONS ===========================

function mask_files = list_tiff_masks(mask_dir)
    files_a = dir(fullfile(mask_dir, '*.tif'));
    files_b = dir(fullfile(mask_dir, '*.tiff'));
    files = [files_a; files_b];

    if isempty(files)
        mask_files = struct('name', {}, 'folder', {});
        return;
    end

    names = {files.name};
    lower_names = cellfun(@lower, names, 'UniformOutput', false);
    [~, order] = sort(lower_names);
    files = files(order);

    % Older MATLAB releases may not include a 'folder' field in dir output.
    if ~isfield(files, 'folder')
        for i = 1:numel(files)
            files(i).folder = mask_dir;
        end
    end

    mask_files = files;
end


function [mask_path, mask_index, method] = find_matching_mask( ...
        mat_name, mask_dir, mask_files, mask_used)

    mask_path = '';
    mask_index = [];
    method = '';

    mat_stem = normalized_file_stem(mat_name);
    mask_stems = cell(1, numel(mask_files));
    for i = 1:numel(mask_files)
        mask_stems{i} = normalized_file_stem(mask_files(i).name);
    end

    available = ~mask_used;

    % First handle the user's exact naming convention directly. Keeping the
    % sample stem intact here means an ID such as "1104-3" is never parsed as
    % arithmetic or split at its hyphen.
    expected_65px_name = [mat_stem '_mask_65px'];
    direct_65px = find(available & strcmp(mask_stems, expected_65px_name));
    if numel(direct_65px) == 1
        mask_index = direct_65px;
        mask_path = fullfile(mask_dir, mask_files(mask_index).name);
        method = 'automatic-direct-65px';
        return;
    end

    mat_key = canonical_pairing_key(mat_name);
    if isempty(mat_key)
        return;
    end
    mask_keys = cell(1, numel(mask_files));
    for i = 1:numel(mask_files)
        mask_keys{i} = canonical_pairing_key(mask_files(i).name);
    end

    exact = find(available & strcmp(mask_keys, mat_key));

    if ~isempty(exact)
        % If more than one mask has the same sample key, prefer the explicitly
        % dilated 65-pixel mask. A remaining tie is intentionally left for
        % manual selection instead of silently choosing the wrong file.
        mask_index = choose_preferred_mask(exact, mask_files);
    end

    if ~isempty(mask_index)
        mask_path = fullfile(mask_dir, mask_files(mask_index).name);
        method = 'automatic-exact-name';
        return;
    end

    partial = [];
    if length(mat_key) >= 3
        for i = 1:numel(mask_files)
            if ~available(i) || length(mask_keys{i}) < 3
                continue;
            end
            if ~isempty(strfind(mask_keys{i}, mat_key)) || ... %#ok<STREMP>
                    ~isempty(strfind(mat_key, mask_keys{i})) %#ok<STREMP>
                partial(end+1) = i; %#ok<AGROW>
            end
        end
    end

    if ~isempty(partial)
        mask_index = choose_preferred_mask(partial, mask_files);
    end

    if ~isempty(mask_index)
        mask_path = fullfile(mask_dir, mask_files(mask_index).name);
        method = 'automatic-partial-name';
    end
end


function key = canonical_pairing_key(file_name)
    key = normalized_file_stem(file_name);

    % Remove common suffixes before comparing sample names. Separators have
    % already been normalized, so for example:
    %   1104-3.mat                 -> 11043
    %   1104-3_mask_65px.tif       -> 11043
    %   1104‑3_mask_65px.tif       -> 11043  (non-ASCII hyphen)
    key = regexprep(key, ...
        '([_-]cell[_-]?mask.*|[_-]mask.*|[_-]pivlab.*|[_-]piv.*|[_-]fttc.*|[_-]results.*)$', ...
        '');

    % Ignoring punctuation makes ASCII '-', Unicode dash variants, spaces,
    % underscores and dots equivalent for sample pairing.
    key = regexprep(key, '[^a-z0-9]', '');
end


function stem = normalized_file_stem(file_name)
    [~, stem, ~] = fileparts(file_name);
    stem = lower(strtrim(stem));

    % Normalize common Unicode dash/minus characters that can appear after
    % copying names from Excel, Word or Finder/Explorer.
    unicode_dashes = {'‐', '‑', '‒', '–', '—', '―', ...
                      '−', '﹘', '﹣', '－'};
    for i = 1:numel(unicode_dashes)
        stem = strrep(stem, unicode_dashes{i}, '-');
    end
    stem = strrep(stem, '＿', '_'); % full-width underscore

    % Treat spaces and dots as ordinary name separators and collapse repeats.
    stem = regexprep(stem, '[\s\.]+', '_');
    stem = regexprep(stem, '_+', '_');
end


function selected = choose_preferred_mask(candidates, mask_files)
    selected = [];
    if isempty(candidates)
        return;
    end
    if numel(candidates) == 1
        selected = candidates(1);
        return;
    end

    scores = zeros(size(candidates));
    for i = 1:numel(candidates)
        stem = normalized_file_stem(mask_files(candidates(i)).name);
        if ~isempty(regexp(stem, ...
                '[_-](cell[_-]?mask|mask)[_-]?65px$', 'once'))
            scores(i) = 3;
        elseif ~isempty(regexp(stem, ...
                '[_-](cell[_-]?mask|mask)([_-].*)?$', 'once'))
            scores(i) = 2;
        else
            scores(i) = 1;
        end
    end

    best = find(scores == max(scores));
    if numel(best) == 1
        selected = candidates(best);
    end
end


function [summary, result] = process_one_pair( ...
        piv_path, mask_path, output_dir, p)

    [~, piv_name, piv_ext] = fileparts(piv_path);
    [~, mask_name, ~] = fileparts(mask_path);
    piv_file_name = [piv_name piv_ext];

    S = load(piv_path);
    if ~isfield(S, 'x') || ~isfield(S, 'y')
        error('The MAT file does not contain PIVlab variables x and y.');
    end

    if isfield(S, 'units')
        units_text = S.units;
        if iscell(units_text)
            units_text = units_text{1};
        end
        if isstring(units_text)
            units_text = char(units_text);
        end
        if ischar(units_text) && ...
                ~isempty(strfind(lower(units_text), '[m]')) %#ok<STREMP>
            error(['This PIVlab file appears calibrated in metres. ', ...
                   'Re-export it without spatial calibration (pixel units).']);
        end
    end

    X = take_frame(S.x, p.frame_index, 'x');
    Y = take_frame(S.y, p.frame_index, 'y');
    [U_raw, V_raw, field_used] = choose_piv_field( ...
        S, p.piv_field, p.frame_index);

    [X, Y, U_raw, V_raw] = normalize_grid_orientation( ...
        X, Y, U_raw, V_raw);

    if ~isequal(size(X), size(Y), size(U_raw), size(V_raw))
        error('x, y, u and v do not have identical matrix dimensions.');
    end

    [ny, nx] = size(X);
    dx_px = median_nonzero(abs(diff(X, 1, 2)));
    dy_px = median_nonzero(abs(diff(Y, 1, 1)));
    if ~(isfinite(dx_px) && isfinite(dy_px) && dx_px > 0 && dy_px > 0)
        error('Could not determine a valid regular PIV grid spacing.');
    end

    %% Load and map the mask to the PIV grid
    mask_raw = imread(mask_path);
    if ndims(mask_raw) == 3
        mask_raw = mask_raw(:, :, 1);
    end
    mask_full = mask_raw > 0;
    if ~p.mask_inside_is_white
        mask_full = ~mask_full;
    end

    [mask_h, mask_w] = size(mask_full);
    if min(X(:)) < 0.5 || max(X(:)) > mask_w + 0.5 || ...
            min(Y(:)) < 0.5 || max(Y(:)) > mask_h + 0.5
        error(['PIV coordinates fall outside the TIFF mask. Confirm that ', ...
               'the mask and bead images have the same crop and image size.']);
    end

    U_for_position = U_raw;
    V_for_position = V_raw;
    U_for_position(~isfinite(U_for_position)) = 0;
    V_for_position(~isfinite(V_for_position)) = 0;

    if strcmpi(p.piv_direction, 'stressed_to_reference')
        direction_sign = -1;
        mask_query_x = X;
        mask_query_y = Y;
    elseif strcmpi(p.piv_direction, 'reference_to_stressed')
        direction_sign = 1;
        mask_query_x = X + U_for_position;
        mask_query_y = Y + V_for_position;
    else
        error(['piv_direction must be ''stressed_to_reference'' or ', ...
               '''reference_to_stressed''.']);
    end

    mask_grid = interp2(double(mask_full), mask_query_x, mask_query_y, ...
                        'nearest', 0) > 0.5;

    if ~any(mask_grid(:))
        error(['The mask does not overlap any PIV vector centres. Check ', ...
               'mask polarity, crop and coordinate alignment.']);
    end
    if nnz(mask_grid) > 0.90 * numel(mask_grid)
        warning(['The mask covers more than 90%% of the PIV grid. Confirm ', ...
                 'that it is not inverted and enough background remains.']);
    end

    %% Clean and convert displacement
    U_px = direction_sign * double(U_raw);
    V_px = direction_sign * double(V_raw);
    valid_raw = isfinite(U_px) & isfinite(V_px);
    missing_fraction = 1 - nnz(valid_raw) / numel(valid_raw);

    if missing_fraction > 0.25
        error(['More than 25%% of PIV vectors are missing. Return to PIVlab, ', ...
               'check validation, and interpolate rejected vectors.']);
    end

    bg_shift_u_px = 0;
    bg_shift_v_px = 0;
    if p.subtract_bg_translation
        bg_for_shift = (~mask_grid) & valid_raw;
        if nnz(bg_for_shift) >= 10
            bg_shift_u_px = median(U_px(bg_for_shift));
            bg_shift_v_px = median(V_px(bg_for_shift));
            U_px = U_px - bg_shift_u_px;
            V_px = V_px - bg_shift_v_px;
        else
            warning(['Fewer than 10 valid vectors are outside the mask. ', ...
                     'Background translation was not subtracted.']);
        end
    end

    U_px = fill_missing_grid(X, Y, U_px);
    V_px = fill_missing_grid(X, Y, V_px);

    pixel_size_m = p.pixel_size_um * 1e-6;
    dx_m = dx_px * pixel_size_m;
    dy_m = dy_px * pixel_size_m;
    U_m = U_px * pixel_size_m;
    V_m = V_px * pixel_size_m;

    %% FTTC on the original PIV grid
    [Tx_Pa, Ty_Pa, U_rec_m, V_rec_m] = fttc_halfspace_l2( ...
        U_m, V_m, dx_m, dy_m, p.young_modulus_Pa, ...
        p.poisson_ratio, p.lambda_m_per_Pa, p.padding_factor);

    Tmag_Pa = hypot(Tx_Pa, Ty_Pa);
    roi = mask_grid & isfinite(Tmag_Pa) & isfinite(U_m) & isfinite(V_m);
    outside_roi = (~mask_grid) & isfinite(Tmag_Pa);

    if nnz(roi) < 4
        error('Fewer than four FTTC grid points lie inside the mask.');
    end

    T_roi = Tmag_Pa(roi);
    dA_m2 = dx_m * dy_m;

    mean_traction_Pa   = mean(T_roi);
    rms_traction_Pa    = sqrt(mean(T_roi .^ 2));
    median_traction_Pa = median(T_roi);
    max_traction_Pa    = max(T_roi);
    analysis_area_um2  = nnz(roi) * dA_m2 * 1e12;

    energy_density_J_m2 = 0.5 * (Tx_Pa .* U_m + Ty_Pa .* V_m);
    strain_energy_J = sum(energy_density_J_m2(roi)) * dA_m2;
    strain_energy_fJ = strain_energy_J * 1e15;

    integrated_traction_N = sum(T_roi) * dA_m2;
    net_force_x_N = sum(Tx_Pa(roi)) * dA_m2;
    net_force_y_N = sum(Ty_Pa(roi)) * dA_m2;

    displacement_rms_nm = ...
        sqrt(mean(U_m(roi).^2 + V_m(roi).^2)) * 1e9;
    residual_m = hypot(U_rec_m - U_m, V_rec_m - V_m);
    reconstruction_residual_rms_nm = ...
        sqrt(mean(residual_m(roi).^2)) * 1e9;

    if any(outside_roi(:))
        outside_mask_rms_Pa = sqrt(mean(Tmag_Pa(outside_roi).^2));
    else
        outside_mask_rms_Pa = NaN;
    end

    summary = table( ...
        mean_traction_Pa, rms_traction_Pa, median_traction_Pa, ...
        max_traction_Pa, strain_energy_J, strain_energy_fJ, ...
        analysis_area_um2, integrated_traction_N, ...
        net_force_x_N, net_force_y_N, displacement_rms_nm, ...
        reconstruction_residual_rms_nm, outside_mask_rms_Pa, ...
        missing_fraction, ...
        'VariableNames', { ...
        'MaskMeanTraction_Pa', 'MaskRMSTraction_Pa', ...
        'MaskMedianTraction_Pa', 'MaskMaxTraction_Pa', ...
        'StrainEnergy_J', 'StrainEnergy_fJ', 'AnalysisArea_um2', ...
        'IntegratedTraction_N', 'NetForceX_N', 'NetForceY_N', ...
        'DisplacementRMS_nm', 'ReconstructionResidualRMS_nm', ...
        'OutsideMaskRMS_Pa', 'MissingPIVFraction'});

    %% Continuous display grid (figures only)
    x_um = X * p.pixel_size_um;
    y_um = Y * p.pixel_size_um;
    [X_display_um, Y_display_um, T_display_Pa, mask_display] = ...
        interpolate_for_display( ...
        x_um, y_um, Tmag_Pa, mask_grid, ...
        p.display_upsample_factor, p.display_interp_method);

    T_masked_display_Pa = T_display_Pa;
    T_masked_display_Pa(~mask_display) = NaN;

    displacement_nm = hypot(U_m, V_m) * 1e9;
    residual_nm = residual_m * 1e9;

    %% Quality-control figure
    fig = figure('Color', 'w', 'Position', [80 80 1250 900], ...
                 'Visible', p.figure_visibility);

    subplot(2, 2, 1);
    imagesc(x_um(1, :), y_um(:, 1), displacement_nm);
    axis image;
    set(gca, 'YDir', 'reverse');
    hold on;
    contour(x_um, y_um, double(mask_grid), [0.5 0.5], ...
            'w', 'LineWidth', 1.2);
    colorbar;
    title('Drift-corrected displacement (nm)');
    xlabel('x (um)'); ylabel('y (um)');

    subplot(2, 2, 2);
    imagesc(X_display_um(1, :), Y_display_um(:, 1), T_display_Pa);
    axis image;
    set(gca, 'YDir', 'reverse');
    caxis(p.traction_color_limits_Pa);
    hold on;
    contour(X_display_um, Y_display_um, double(mask_display), ...
            [0.5 0.5], 'w', 'LineWidth', 1.2);
    cb_full = colorbar;
    ylabel(cb_full, 'Traction magnitude (Pa)');
    title('Continuous-display reconstructed traction');
    xlabel('x (um)'); ylabel('y (um)');

    subplot(2, 2, 3);
    h_img = imagesc(X_display_um(1, :), Y_display_um(:, 1), ...
                    T_masked_display_Pa);
    set(h_img, 'AlphaData', ~isnan(T_masked_display_Pa));
    set(gca, 'Color', [0.82 0.82 0.82], 'YDir', 'reverse');
    axis image;
    caxis(p.traction_color_limits_Pa);
    hold on;
    contour(X_display_um, Y_display_um, double(mask_display), ...
            [0.5 0.5], 'w', 'LineWidth', 1.2);

    rows = 1:p.quiver_stride:ny;
    cols = 1:p.quiver_stride:nx;
    Tx_plot = Tx_Pa(rows, cols);
    Ty_plot = Ty_Pa(rows, cols);
    plot_mask = mask_grid(rows, cols);
    Tx_plot(~plot_mask) = NaN;
    Ty_plot(~plot_mask) = NaN;
    quiver(x_um(rows, cols), y_um(rows, cols), ...
           Tx_plot, Ty_plot, p.quiver_scale, 'k', ...
           'LineWidth', p.quiver_line_width);

    cb_masked = colorbar;
    ylabel(cb_masked, 'Traction magnitude (Pa)');
    title(sprintf('Mask traction | mean = %.1f Pa', mean_traction_Pa));
    xlabel('x (um)'); ylabel('y (um)');

    subplot(2, 2, 4);
    imagesc(x_um(1, :), y_um(:, 1), residual_nm);
    axis image;
    set(gca, 'YDir', 'reverse');
    hold on;
    contour(x_um, y_um, double(mask_grid), [0.5 0.5], ...
            'w', 'LineWidth', 1.2);
    colorbar;
    title('Displacement reconstruction residual (nm)');
    xlabel('x (um)'); ylabel('y (um)');

    colormap(fig, parula(256));
    try
        sgtitle(sprintf(['%s | E = %.0f Pa, nu = %.2f, ', ...
                         'lambda = %.2g m/Pa'], ...
                        piv_name, p.young_modulus_Pa, ...
                        p.poisson_ratio, p.lambda_m_per_Pa), ...
                'Interpreter', 'none');
    catch
        % sgtitle is unavailable in some older MATLAB releases.
    end

    %% Separate continuous mask-only heatmap
    heatmap_fig = figure('Color', 'w', 'Position', [100 100 720 600], ...
                         'Visible', p.figure_visibility);
    h_heatmap = imagesc(X_display_um(1, :), Y_display_um(:, 1), ...
                        T_masked_display_Pa);
    set(h_heatmap, 'AlphaData', ~isnan(T_masked_display_Pa));
    set(gca, 'Color', [0.82 0.82 0.82], 'YDir', 'reverse');
    axis image;
    caxis(p.traction_color_limits_Pa);
    hold on;
    contour(X_display_um, Y_display_um, double(mask_display), ...
            [0.5 0.5], 'w', 'LineWidth', 1.2);

    % Direction arrows are sampled on the original FTTC grid. The heatmap
    % interpolation above is display-only and does not alter vector direction
    % or any numerical traction statistic.
    quiver(x_um(rows, cols), y_um(rows, cols), ...
           Tx_plot, Ty_plot, p.quiver_scale, 'k', ...
           'LineWidth', p.quiver_line_width);

    cb_heatmap = colorbar;
    ylabel(cb_heatmap, 'Traction magnitude (Pa)');
    colormap(heatmap_fig, parula(256));
    title(sprintf('%s | mean = %.1f Pa | RMS = %.1f Pa', ...
                  piv_name, mean_traction_Pa, rms_traction_Pa), ...
                  'Interpreter', 'none');
    xlabel('x (um)'); ylabel('y (um)');

    if max_traction_Pa > p.traction_color_limits_Pa(2)
        warning(['Some mask traction values exceed %.0f Pa. They are ', ...
                 'saturated only in figures; numerical values are unchanged.'], ...
                 p.traction_color_limits_Pa(2));
    end

    %% Save individual outputs
    safe_piv_name = safe_file_stem(piv_name);
    safe_mask_name = safe_file_stem(mask_name);
    output_stem = [safe_piv_name '_' safe_mask_name];

    out_mat = fullfile(output_dir, ...
        [output_stem '_FTTC_masked_results.mat']);
    out_qc_png = fullfile(output_dir, ...
        [output_stem '_FTTC_QC_continuous.png']);
    out_heatmap_png = fullfile(output_dir, ...
        [output_stem '_FTTC_masked_continuous_vectors_0-150Pa.png']);

    result = struct();
    result.source_piv_file = piv_path;
    result.source_mask_file = mask_path;
    result.parameters = p;
    result.parameters.piv_field_used = field_used;
    result.parameters.background_shift_u_px = bg_shift_u_px;
    result.parameters.background_shift_v_px = bg_shift_v_px;
    result.x_px = X;
    result.y_px = Y;
    result.displacement_x_m = U_m;
    result.displacement_y_m = V_m;
    result.reconstructed_displacement_x_m = U_rec_m;
    result.reconstructed_displacement_y_m = V_rec_m;
    result.traction_x_Pa = Tx_Pa;
    result.traction_y_Pa = Ty_Pa;
    result.traction_magnitude_Pa = Tmag_Pa;
    result.energy_density_J_m2 = energy_density_J_m2;
    result.mask_on_grid = mask_grid;
    result.summary = summary;

    % These fine-grid fields are for visualization only.
    result.display.x_um = X_display_um;
    result.display.y_um = Y_display_um;
    result.display.traction_magnitude_Pa = T_display_Pa;
    result.display.mask = mask_display;

    save(out_mat, 'result', '-v7.3');
    print(fig, out_qc_png, '-dpng', '-r300');
    print(heatmap_fig, out_heatmap_png, '-dpng', '-r300');

    if p.close_figures_after_save
        close(fig);
        close(heatmap_fig);
    end

    fprintf('Saved individual outputs for %s\n', piv_file_name);
end


function safe_name = safe_file_stem(name)
    % Replace only characters forbidden in common Windows/macOS file names;
    % preserve Chinese and other valid Unicode sample names.
    safe_name = regexprep(name, '[\\/:*?"<>|]', '_');
    if isempty(safe_name)
        safe_name = 'sample';
    end
end


function [Xq, Yq, Vq, mask_q] = interpolate_for_display( ...
        X, Y, V, mask, upsample_factor, method)

    if upsample_factor < 1 || upsample_factor ~= round(upsample_factor)
        error('display_upsample_factor must be a positive integer.');
    end

    x = X(1, :);
    y = Y(:, 1);

    [x, x_order] = sort(x);
    [y, y_order] = sort(y);
    V_sorted = V(y_order, x_order);
    mask_sorted = mask(y_order, x_order);

    nx_q = (numel(x) - 1) * upsample_factor + 1;
    ny_q = (numel(y) - 1) * upsample_factor + 1;
    x_q = linspace(x(1), x(end), nx_q);
    y_q = linspace(y(1), y(end), ny_q);
    [Xq, Yq] = meshgrid(x_q, y_q);

    try
        Vq = interp2(x, y, V_sorted, Xq, Yq, method);
    catch interpolation_error
        warning(['Display interpolation method ''%s'' failed (%s). ', ...
                 'Falling back to linear interpolation.'], ...
                 method, interpolation_error.message);
        Vq = interp2(x, y, V_sorted, Xq, Yq, 'linear');
    end

    % Cubic interpolation can produce tiny negative overshoots even though
    % traction magnitude is non-negative.
    Vq(Vq < 0) = 0;
    mask_q = interp2(x, y, double(mask_sorted), Xq, Yq, ...
                     'nearest', 0) > 0.5;
end


function A = take_frame(raw, frame_index, field_name)
    if iscell(raw)
        if frame_index < 1 || frame_index > numel(raw) || ...
                isempty(raw{frame_index})
            error('Frame %d is unavailable in variable %s.', ...
                  frame_index, field_name);
        end
        A = raw{frame_index};
    elseif isnumeric(raw) && ndims(raw) == 3 && size(raw, 3) > 1
        if frame_index > size(raw, 3)
            error('Frame %d is unavailable in variable %s.', ...
                  frame_index, field_name);
        end
        A = raw(:, :, frame_index);
    else
        if frame_index ~= 1
            warning('Variable %s is a single frame; frame 1 was used.', ...
                    field_name);
        end
        A = raw;
    end
    A = double(A);
end


function [U, V, mode_used] = choose_piv_field(S, requested_mode, frame_index)
    candidates = {lower(requested_mode), 'filtered', 'original'};
    checked = {};

    for k = 1:numel(candidates)
        mode_name = candidates{k};
        if any(strcmp(checked, mode_name))
            continue;
        end
        checked{end+1} = mode_name; %#ok<AGROW>
        u_name = ['u_' mode_name];
        v_name = ['v_' mode_name];

        if isfield(S, u_name) && isfield(S, v_name)
            try
                U_try = take_frame(S.(u_name), frame_index, u_name);
                V_try = take_frame(S.(v_name), frame_index, v_name);
                if ~isempty(U_try) && ~isempty(V_try)
                    U = U_try;
                    V = V_try;
                    mode_used = mode_name;
                    if ~strcmpi(mode_used, requested_mode)
                        warning(['Requested PIV field was unavailable; ', ...
                                 'using %s.'], mode_used);
                    end
                    return;
                end
            catch
                % Try the next candidate.
            end
        end
    end

    error(['No usable displacement variables were found. Expected ', ...
           'u_filtered/v_filtered or u_original/v_original.']);
end


function [X, Y, U, V] = normalize_grid_orientation(X, Y, U, V)
    x_horizontal = median_nonzero(abs(diff(X, 1, 2)));
    y_vertical   = median_nonzero(abs(diff(Y, 1, 1)));
    x_vertical   = median_nonzero(abs(diff(X, 1, 1)));
    y_horizontal = median_nonzero(abs(diff(Y, 1, 2)));

    normal_score = x_horizontal + y_vertical;
    transposed_score = x_vertical + y_horizontal;

    if normal_score == 0 && transposed_score == 0
        error('The PIV x/y coordinate grids are invalid.');
    end
    if transposed_score > normal_score
        X = X.';
        Y = Y.';
        U = U.';
        V = V.';
    end
end


function value = median_nonzero(A)
    values = double(A(:));
    values = values(isfinite(values));

    if isempty(values)
        value = 0;
        return;
    end

    cutoff = max(max(values) * 1e-10, eps);
    values = values(values > cutoff);

    if isempty(values)
        value = 0;
    else
        value = median(values);
    end
end


function Z = fill_missing_grid(X, Y, Z)
    valid = isfinite(Z);
    if all(valid(:))
        return;
    end
    if nnz(valid) < 4
        error('Too few valid PIV vectors remain for interpolation.');
    end

    missing = ~valid;
    Z(missing) = griddata(X(valid), Y(valid), Z(valid), ...
                          X(missing), Y(missing), 'linear');

    still_missing = ~isfinite(Z);
    if any(still_missing(:))
        valid2 = isfinite(Z);
        Z(still_missing) = griddata(X(valid2), Y(valid2), Z(valid2), ...
                                    X(still_missing), Y(still_missing), ...
                                    'nearest');
    end

    if any(~isfinite(Z(:)))
        error('Some missing PIV vectors could not be interpolated.');
    end
end


function [Tx, Ty, U_rec, V_rec] = fttc_halfspace_l2( ...
        U, V, dx, dy, E, nu, lambda, padding_factor)

    if E <= 0 || nu < 0 || nu >= 0.5 || lambda <= 0
        error('Require E>0, 0<=nu<0.5 and lambda>0.');
    end
    if padding_factor < 1
        error('padding_factor must be at least 1.');
    end

    [ny, nx] = size(U);
    ny_pad = max(ny, ceil(padding_factor * ny));
    nx_pad = max(nx, ceil(padding_factor * nx));

    row0 = floor((ny_pad - ny) / 2) + 1;
    col0 = floor((nx_pad - nx) / 2) + 1;
    rows = row0:(row0 + ny - 1);
    cols = col0:(col0 + nx - 1);

    U_pad = zeros(ny_pad, nx_pad);
    V_pad = zeros(ny_pad, nx_pad);
    U_pad(rows, cols) = U;
    V_pad(rows, cols) = V;

    kx = fft_wave_numbers(nx_pad, dx);
    ky = fft_wave_numbers(ny_pad, dy);
    [KX, KY] = meshgrid(kx, ky);
    K = hypot(KX, KY);
    K_safe = K;
    K_safe(1, 1) = 1;

    prefactor = 2 * (1 + nu) ./ (E * K_safe.^3);
    Gxx = prefactor .* (K.^2 - nu * KX.^2);
    Gyy = prefactor .* (K.^2 - nu * KY.^2);
    Gxy = prefactor .* (-nu * KX .* KY);
    Gxx(1, 1) = 0;
    Gyy(1, 1) = 0;
    Gxy(1, 1) = 0;

    if mod(nx_pad, 2) == 0
        Gxy(:, nx_pad/2 + 1) = 0;
    end
    if mod(ny_pad, 2) == 0
        Gxy(ny_pad/2 + 1, :) = 0;
    end

    U_hat = fft2(U_pad);
    V_hat = fft2(V_pad);

    lambda2 = lambda^2;
    A11 = Gxx.^2 + Gxy.^2 + lambda2;
    A12 = Gxy .* (Gxx + Gyy);
    A22 = Gxy.^2 + Gyy.^2 + lambda2;
    B1 = Gxx .* U_hat + Gxy .* V_hat;
    B2 = Gxy .* U_hat + Gyy .* V_hat;
    determinant = A11 .* A22 - A12.^2;

    Tx_hat = (A22 .* B1 - A12 .* B2) ./ determinant;
    Ty_hat = (A11 .* B2 - A12 .* B1) ./ determinant;
    Tx_hat(1, 1) = 0;
    Ty_hat(1, 1) = 0;

    U_rec_hat = Gxx .* Tx_hat + Gxy .* Ty_hat;
    V_rec_hat = Gxy .* Tx_hat + Gyy .* Ty_hat;

    Tx_pad = real(ifft2(Tx_hat));
    Ty_pad = real(ifft2(Ty_hat));
    U_rec_pad = real(ifft2(U_rec_hat));
    V_rec_pad = real(ifft2(V_rec_hat));

    Tx = Tx_pad(rows, cols);
    Ty = Ty_pad(rows, cols);
    U_rec = U_rec_pad(rows, cols);
    V_rec = V_rec_pad(rows, cols);
end


function k = fft_wave_numbers(n, spacing)
    if mod(n, 2) == 0
        indices = [0:(n/2 - 1), -n/2:-1];
    else
        half = (n - 1) / 2;
        indices = [0:half, -half:-1];
    end
    k = (2 * pi / (n * spacing)) * indices;
end
