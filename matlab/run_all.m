clear;
clc;
close all;

plot_files = {
	'q1_theoretical_noise_vs_gamma.png', ...
	'q1_theoretical_sqnr_vs_gamma.png', ...
	'q1_theory_vs_empirical_sqnr.png', ...
	'q2_receiver_A_xcorr_db.png', ...
	'q2_receiver_B_xcorr_db.png', ...
	'q2_psd_before_after_whitening.png', ...
	'q2_receivers_overlay_db.png', ...
	'q2_receivers_window_1_1000_db.png', ...
	'q2_psd_raw_vs_whitened_rad.png', ...
	'q2_receivers_extended_lag_db.png', ...
	'q3_rc_impulse_beta_comparison.png', ...
	'q3_rc_frequency_beta_comparison.png'
};

% Run from anywhere: scripts resolve data/, figures/ and results/ from the repo root.
scriptdir = fileparts(mfilename('fullpath'));
figdir = fullfile(fileparts(scriptdir), 'figures');

for k = 1:numel(plot_files)
	f = fullfile(figdir, plot_files{k});
	if exist(f, 'file') == 2
		delete(f);
	end
end

fprintf('\n=== Running solve_q1_quantizer.m ===\n');
run(fullfile(fileparts(mfilename('fullpath')), 'solve_q1_quantizer.m'));  % path recomputed: each script calls clear

fprintf('\n=== Running solve_q2_radar.m ===\n');
run(fullfile(fileparts(mfilename('fullpath')), 'solve_q2_radar.m'));  % path recomputed: each script calls clear

fprintf('\n=== Running solve_q3_rc_plots.m ===\n');
run(fullfile(fileparts(mfilename('fullpath')), 'solve_q3_rc_plots.m'));  % path recomputed: each script calls clear

fprintf('\nAll MATLAB scripts finished.\n');
