function [base_seed, n_workers] = resampling_setup(obj)
% resampling_setup  Seed and parfor worker count for resampling loops.
%
% Used by bootstrap, permutation_test and stability_selection. Each
% iteration b draws its resample from its own substream of one base stream
% (see resample_stream), so:
%   - resamples are independent of each other, even though fit() re-seeds
%     the global random stream with obj.random_state on every call
%     (which previously made every resample after the first identical);
%   - results are identical in serial and parallel runs, and do not depend
%     on how parfor schedules iterations across workers.
%
% :Outputs:
%   **base_seed:** obj.random_state if set; otherwise drawn from the
%        caller's global random stream (so unseeded runs differ, and still
%        follow the user's rng() settings).
%
%   **n_workers:** maximum number of parfor workers. 0 (serial on the
%        client, no pool start-up) unless obj.use_parallel is true (use the
%        default pool) or a number > 1 (use at most that many workers).
%        Without the Parallel Computing Toolbox parfor runs serially anyway.

if ~isempty(obj.random_state)
    base_seed = double(obj.random_state);
else
    base_seed = randi(2^31 - 1);
end

up = obj.use_parallel;
if isempty(up) || (islogical(up) && ~up) || (isnumeric(up) && up <= 0)
    n_workers = 0;
elseif islogical(up) || up == 1
    n_workers = Inf;
else
    n_workers = double(up);
end
end
