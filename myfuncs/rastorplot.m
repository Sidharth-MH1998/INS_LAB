%% ===== VM + VL MU PULSE RASTER PLOTS WITH FORCE OVERLAY =====

fs = fsamp;                  % e.g. 2048
nSamples = size(force, 2);   % force is 1 x time
t_total = nSamples / fs;

% Force time axis
f_force = force(:);
t_force = (0:length(f_force)-1) / fs;

% Normalize force separately for plotting on MU axis
force_min = min(f_force);
force_max = max(f_force);

MU_data = {MUPulses_VM, MUPulses_VL};
MU_names = {'VM', 'VL'};

figure('Color','w','Position',[100 100 1200 750]);

for subplot_i = 1:2

    MUPulses = MU_data{subplot_i};
    muscleName = MU_names{subplot_i};

    n_MUs = length(MUPulses);

    %% --- Count spikes and sort MUs ---
    n_spikes = cellfun(@length, MUPulses);

    % Sort ascending so high spike-count MUs appear at bottom after reversing y labels
    [n_spikes_sorted, sort_idx] = sort(n_spikes, 'descend');
    MUPulses_sorted = MUPulses(sort_idx);

    colors = lines(n_MUs);

    subplot(2,1,subplot_i);
    hold on;

    %% --- Plot force overlay ---
    if force_max > force_min
        f_scaled = 0.5 + (f_force - force_min) / ...
            (force_max - force_min) * n_MUs;
    else
        f_scaled = ones(size(f_force)) * (n_MUs / 2);
    end

    plot(t_force, f_scaled, 'k-', ...
        'LineWidth', 1.3, ...
        'DisplayName', 'Force');

    %% --- Raster plot ---
    for mu = 1:n_MUs

        pulses = MUPulses_sorted{mu};

        % keep valid pulse sample indices
        pulses = pulses(pulses >= 1 & pulses <= nSamples);

        t = (pulses - 1) / fs;

        if isempty(t)
            continue;
        end

        % y position reversed:
        % highest spike count gets smallest y value, so appears at bottom
        y_pos = mu;

        plot([t; t], ...
             repmat([y_pos-0.35; y_pos+0.35], 1, numel(t)), ...
             'Color', colors(mu,:), ...
             'LineWidth', 1.2);
    end

    %% --- Spike count labels ---
    for mu = 1:n_MUs
        text(t_total * 1.01, mu, ...
            sprintf('MU %d: %d spikes', sort_idx(mu), n_spikes_sorted(mu)), ...
            'Color', colors(mu,:), ...
            'FontSize', 9, ...
            'VerticalAlignment', 'middle');
    end

    yticks(1:n_MUs);
    yticklabels(arrayfun(@(mu) ...
        sprintf('MU %d', sort_idx(mu)), ...
        1:n_MUs, 'UniformOutput', false));

    xlabel('Time (s)');
    ylabel([muscleName ' Motor Unit']);
    title([muscleName ' MU Pulses Raster Plot + Force']);

    xlim([0 t_total * 1.15]);
    ylim([0.5 n_MUs + 0.5]);

    grid on;
    box on;
end

sgtitle('VM and VL Motor Unit Pulse Raster Plots with Force Overlay', ...
    'FontSize', 14, ...
    'FontWeight', 'bold');