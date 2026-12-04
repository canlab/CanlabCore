function tests = canlab_test_regress
%CANLAB_TEST_REGRESS Voxelwise regression smoke tests.

tests = functiontests(localfunctions);
end


function test_regress_with_intercept_only(tc)
% With a constant predictor, regress should run and produce stat output.
obj = canlab_get_sample_fmri_data();
n = size(obj.dat, 2);
obj.X = ones(n, 1);
out = regress(obj, 0.05, 'unc', 'noverbose', 'nodisplay');
tc.verifyTrue(isstruct(out) || isobject(out));
end


function test_regress_with_one_random_predictor(tc)
% Set a random regressor and verify regress runs end-to-end.
rng(0);
obj = canlab_get_sample_fmri_data();
n = size(obj.dat, 2);
obj.X = randn(n, 1);
out = regress(obj, 0.05, 'unc', 'noverbose', 'nodisplay');
tc.verifyTrue(isstruct(out) || isobject(out));
end


function test_regress_AR_contrasts_match_gls(tc)
% In 'AR' (GLS) mode, contrast SE / t / p must come from the GLS fit
% (fit_gls2), not the OLS formula diag(C'*inv(X'*X)*C).^.5 * sigma, which
% ignores autocorrelation and inflated t (previously ~18% false positives at
% p < .05 for AR(1) noise with phi = .6).
tc.assumeNotEmpty(which('fgls'), 'Econometrics Toolbox (fgls) not available');
rng(11);
nT = 120; nv = 60; phi = 0.6;
obj = canlab_get_sample_fmri_data();
m = get_wh_image(obj, 1); m.dat = zeros(size(m.dat)); m.dat(1:nv) = 1;
obj = remove_empty(apply_mask(obj, m));
blk = repmat([ones(10, 1); zeros(10, 1)], nT / 20, 1);
A = blk .* repmat([ones(20, 1); zeros(20, 1)], nT / 40, 1);
X = [A, blk - A];
E = filter(1, [1 -phi], randn(nT, nv));          % AR(1) noise, no true effect
obj.dat = single(E');
obj.X = X;
obj.removed_images = false(nT, 1);
C = [1 -1 0]';                                    % regress appends the intercept
out = regress(obj, 'AR', 1, 'C', C, 'noverbose', 'nodisplay');
gls_t = zeros(nv, 1); gls_se = zeros(nv, 1);
for i = 1:nv
    [~, ~, ~, ~, gls_t(i), ~, ~, ~, ~, ~, gls_se(i)] = fit_gls2(double(E(:, i)), [X ones(nT, 1)], C, 1);
end
tc.verifyEqual(double(out.contrast_t.dat(:)), gls_t, 'AbsTol', 1e-4);
tc.verifyEqual(double(out.contrast_t.ste(:)), gls_se, 'RelTol', 1e-4);
tc.verifyEqual(double(out.contrast_estimates.ste(:)), gls_se, 'RelTol', 1e-4);
end
