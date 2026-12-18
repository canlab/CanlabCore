function [r_corr, dat, sl_size] = searchlight_correlation(mask1, mask2, varargin)
% Calculate the local pattern similarity between two pattern maps using
% the searchlight approach. 
%
% :Usage:
% ::
%
%     [r_corr, dat, sl_size] = searchlight_correlation(mask1, mask2, [additional_inputs])
% 
%
% :Inputs:
%
%   **mask1:**
%        pattern or activation map(s) 1
%
%   **mask2:**
%        pattern or activation map(s) 2
%
%        Either input can hold several images (e.g. one per subject). With
%        the same number of images in both, image j of mask1 is correlated
%        with image j of mask2; a single image is correlated with every
%        image of the other input. r_corr and dat then have one column per
%        image pair.
%
% :Optional inputs: 
%
%   **'r':**
%        searchlight sphere radius (in voxel) (default: r = 4 voxels)
%
%   **'type':**
%        This calls corr.m, and can take 'type' option.
%
%        'Pearson' (default), 'Kendall', 'Spearman'.
%
% :Outputs:
%
%   **r_corr:**
%        Correlation between weights of two pattern masks
%
%   **dat:**
%        This contains a statistic_image object that contain 
%        correlation values between weights of two pattern masks 
%        (=r_corr; in .dat) and p values for the correlation values 
%        (in .p). 
%
%   **sl_size:**
%        The number of voxels within each searchlight. Based on this 
%        number, you can detect searchlights on the edge (searchlights 
%        with low sl_size should be on the edge of the brain.
%
% ..
%     Author and copyright information:
%
%     Copyright (C) 2014  Wani Woo
%
%     This program is free software: you can redistribute it and/or modify
%     it under the terms of the GNU General Public License as published by
%     the Free Software Foundation, either version 3 of the License, or
%     (at your option) any later version.
%
%     This program is distributed in the hope that it will be useful,
%     but WITHOUT ANY WARRANTY; without even the implied warranty of
%     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
%     GNU General Public License for more details.
%
%     You should have received a copy of the GNU General Public License
%     along with this program.  If not, see <http://www.gnu.org/licenses/>.
% ..
%
% :Examples:
% ::
%
%    mask1 = which('weights_NSF_grouppred_cvpcr.img');
%    mask2 = which('nonnoc_v6_109subjmap_mean.nii');
%
%    [r, dat] = searchlight_correlation(mask1, mask2, 'r', 5);

 
r = 4; % default radius (in voxel)
corr_type = 'Pearson';

% parsing varargin

for i = 1:length(varargin)
    if ischar(varargin{i})
        switch varargin{i}
            % functional commands
            case 'type'
                corr_type = varargin{i+1};
            case 'r' % radius
                r = varargin{i+1};
        end
    end
end

dat1 = fmri_data(mask1); dat1 = remove_empty(dat1);
dat2 = fmri_data(mask2); dat2 = remove_empty(dat2);

isdiff = compare_space(dat1, dat2);

if isdiff == 1 % diff space, not just diff voxels
    % resample to the image with bigger voxel size
    [~, idx] = max([abs(dat1.volInfo.mat(1,1)), abs(dat2.volInfo.mat(1,1))]);
    
    if idx == 1
        dat2 = resample_space(dat2, dat1);
    else
        dat1 = resample_space(dat1, dat2);
    end
    
end

% Work in the full in-mask space of both images and keep the voxels with data
% in BOTH. remove_empty on each object separately can remove different voxels
% from each, and then row i of dat1.dat and row i of dat2.dat are different
% voxels (the xyzlist check below does not see that, as xyzlist is the
% full in-mask list).
dat1 = replace_empty(dat1);
dat2 = replace_empty(dat2);

if size(dat1.dat, 1) ~= size(dat2.dat, 1) || any(dat1.volInfo.xyzlist(:) ~= dat2.volInfo.xyzlist(:)), error('dat and dat2 should be in the same space.'); end

n1 = size(dat1.dat, 2);
n2 = size(dat2.dat, 2);
if n1 ~= n2 && min(n1, n2) ~= 1
    error('mask1 and mask2 should have the same number of images, or one of them a single image (%d and %d given).', n1, n2);
end
nimg = max(n1, n2);

hasdat = @(x) any(x ~= 0 & ~isnan(x), 2);
keep = hasdat(dat1.dat) & hasdat(dat2.dat);

X1 = double(dat1.dat(keep, :));
X2 = double(dat2.dat(keep, :));
xyz = double(dat1.volInfo.xyzlist(keep, :));   % double: xyzlist can be uint16

n = size(xyz, 1);

r_corr = NaN(n, nimg);
p_corr = NaN(n, nimg);
sl_size = zeros(n, 1);

fprintf('\n Calculating correlation for voxel                 ');
for i = 1:n %(1):vox_to_run(10)
    fprintf('\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b%07d/%07d', i, n);
    searchlight_indx = searchlight_sphere_prep(xyz, i, r);
    % index ROWS of each image: a logical index alone on a voxels x images
    % matrix selects from the first column only
    for j = 1:nimg
        [r_corr(i, j), p_corr(i, j)] = corr(X1(searchlight_indx, min(j, n1)), X2(searchlight_indx, min(j, n2)), 'type', corr_type);
    end
    sl_size(i) = sum(searchlight_indx);
end

dat = statistic_image;
dat.volInfo = dat1.volInfo;
dat.removed_voxels = ~keep;
dat.dat = r_corr;
dat.p = p_corr;
dat.removed_images = false(nimg, 1);

end

% ========== SUBFUNCTION ===========

function indx = searchlight_sphere_prep(xyz, i, r)
xyz = double(xyz); % volInfo.xyzlist can be unsigned (uint16): differences below the seed would saturate at 0
seed = xyz(i,:);
indx = sum([xyz(:,1)-seed(1) xyz(:,2)-seed(2) xyz(:,3)-seed(3)].^2, 2) <= r.^2;
end


