function tests = canlab_test_predictive_model_resampling
%CANLAB_TEST_PREDICTIVE_MODEL_RESAMPLING Resampling correctness for @predictive_model.
%
% bootstrap, permutation_test and stability_selection draw each resample from
% its own random substream. These tests guard against the former bug where
% fit() re-seeded the global stream with random_state inside the loop, making
% every resample after the first identical. They also check reproducibility
% with a seed, variation without one, and that use_parallel (parfor) gives the
% same results as serial runs. Synthetic data; runs in seconds.
tests = functiontests(localfunctions);
end


function setupOnce(tc)   %#ok<*DEFNU>
rng(7);
n = 60; p = 15;
X = randn(n, p);
tc.TestData.X = X;
tc.TestData.Y = X(:, 1) - 0.5 * X(:, 2) + randn(n, 1);
tc.TestData.groups = repelem((1:20)', 3);
end


function pm = model(seed, varargin)
pm = predictive_model('algorithm', 'pcr', 'task', 'regression', 'random_state', seed, varargin{:});
end


function n = n_unique_columns(W)
n = size(unique(round(W', 10), 'rows'), 1);
end


% ---------------------------------------------------------------------
% bootstrap
% ---------------------------------------------------------------------

function test_bootstrap_resamples_differ_with_seed(tc)
pm = bootstrap(model(0), tc.TestData.X, tc.TestData.Y, 'nboot', 8, 'verbose', false);
tc.verifyEqual(n_unique_columns(pm.weights.boot_w), 8, ...
    'each bootstrap resample should differ when random_state is set');
end


function test_bootstrap_grouped_resamples_differ_with_seed(tc)
pm = bootstrap(model(0), tc.TestData.X, tc.TestData.Y, 'nboot', 8, ...
    'groups', tc.TestData.groups, 'verbose', false);
tc.verifyEqual(n_unique_columns(pm.weights.boot_w), 8);
end


function test_bootstrap_reproducible_with_seed(tc)
a = bootstrap(model(3), tc.TestData.X, tc.TestData.Y, 'nboot', 6, 'verbose', false);
b = bootstrap(model(3), tc.TestData.X, tc.TestData.Y, 'nboot', 6, 'verbose', false);
tc.verifyEqual(a.weights.boot_w, b.weights.boot_w);
end


function test_bootstrap_varies_without_seed(tc)
a = bootstrap(model([]), tc.TestData.X, tc.TestData.Y, 'nboot', 6, 'verbose', false);
b = bootstrap(model([]), tc.TestData.X, tc.TestData.Y, 'nboot', 6, 'verbose', false);
tc.verifyNotEqual(a.weights.boot_w, b.weights.boot_w);
end


% ---------------------------------------------------------------------
% permutation_test
% ---------------------------------------------------------------------

function test_permutation_nulls_differ_with_seed(tc)
pm = permutation_test(model(0), tc.TestData.X, tc.TestData.Y, 'nperm', 8, 'verbose', false);
ns = pm.permutation_results.null_scores;
tc.verifyEqual(numel(unique(round(ns, 10))), 8, ...
    'each permutation should differ when random_state is set');
end


function test_permutation_reproducible_with_seed(tc)
a = permutation_test(model(3), tc.TestData.X, tc.TestData.Y, 'nperm', 6, 'verbose', false);
b = permutation_test(model(3), tc.TestData.X, tc.TestData.Y, 'nperm', 6, 'verbose', false);
tc.verifyEqual(a.permutation_results.null_scores, b.permutation_results.null_scores);
end


% ---------------------------------------------------------------------
% stability_selection
% ---------------------------------------------------------------------

function test_stability_selection_resamples_differ_with_seed(tc)
pm = stability_selection(model(0), tc.TestData.X, tc.TestData.Y, 'nboot', 20, 'k', 5, 'verbose', false);
f = pm.diagnostics.stability_selection.selection_freq;
% identical resamples would make every frequency exactly 0 or 1
tc.verifyTrue(any(f > 0 & f < 1), 'selection frequencies should vary across resamples');
end


% ---------------------------------------------------------------------
% use_parallel
% ---------------------------------------------------------------------

function test_use_parallel_off_by_default_starts_no_pool(tc)
tc.assumeTrue(license('test', 'Distrib_Computing_Toolbox') && ~isempty(ver('parallel')), ...
    'Parallel Computing Toolbox not available');
pool_before = gcp('nocreate');
tc.assumeEmpty(pool_before, 'a parallel pool is already running');
bootstrap(model(0), tc.TestData.X, tc.TestData.Y, 'nboot', 4, 'verbose', false);
tc.verifyEmpty(gcp('nocreate'), 'serial (default) runs should not start a parallel pool');
end


function test_parallel_matches_serial(tc)
tc.assumeTrue(license('test', 'Distrib_Computing_Toolbox') && ~isempty(ver('parallel')), ...
    'Parallel Computing Toolbox not available');
ser = bootstrap(model(5), tc.TestData.X, tc.TestData.Y, 'nboot', 6, 'verbose', false);
par = bootstrap(model(5, 'use_parallel', true), tc.TestData.X, tc.TestData.Y, 'nboot', 6, 'verbose', false);
tc.verifyEqual(par.weights.boot_w, ser.weights.boot_w, 'AbsTol', 1e-10);
pser = permutation_test(model(5), tc.TestData.X, tc.TestData.Y, 'nperm', 4, 'verbose', false);
ppar = permutation_test(model(5, 'use_parallel', true), tc.TestData.X, tc.TestData.Y, 'nperm', 4, 'verbose', false);
tc.verifyEqual(ppar.permutation_results.null_scores, pser.permutation_results.null_scores, 'AbsTol', 1e-10);
end
