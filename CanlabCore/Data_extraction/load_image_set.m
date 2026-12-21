function [image_obj, networknames, imagenames] = load_image_set(image_names_or_keyword, varargin)
% load_image_set Locate a series of images on the path and load them into an fmri_data object.
%
% :Usage:
% ::
%
%     [image_obj, networknames, imagenames] = load_image_set(image_names_or_keyword, [optional inputs])
%
% Useful for loading sets of canonical masks or predictive 'signature'
% patterns. The function:
%
%   - Checks whether images exist on the MATLAB path.
%   - Returns full image names with path names.
%   - Returns formatted networknames for plot labels.
%
% This function is a central registry that resolves a keyword (e.g.,
% 'emotionreg', 'npsplus', 'kragel18') to a known image set on the
% MATLAB path and returns the loaded images. If a string that is not a
% recognized keyword is passed, it is treated as a list of filenames and
% loaded directly. Some image sets are stored in the CANlab
% Neuroimaging_Pattern_Masks repository, some in MasksPrivate, and other
% (unlisted) datasets can be loaded if you have a load_<dataset>.m file
% in your path (this is intended for extensions in other libraries).
%
% Most keywords return an **fmri_data** object; surface / grayordinate
% (CIFTI) map sets return an **fmri_surface_data** object.
%
% ----------------------------------------------------------------------
% TIP: To see everything you can load, run:
%
%     load_image_set('list')
%
% This prints a series of categorized tables to the screen -- multivariate
% signatures, person-level datasets, network/ICA/topic maps, surface (CIFTI)
% map sets, gradient/basis maps, and meta-analysis/receptor maps -- each
% under a descriptive title. It also RETURNS a struct whose fields are those
% tables, so you can query them programmatically:
%
%     tmp = load_image_set('list');   % tmp.signatures, tmp.datasets,
%                                     % tmp.networks, tmp.surface, ...
% ----------------------------------------------------------------------
%
% ..
%     Author and copyright information:
%
%     Copyright (C) 2016 Tor Wager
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
% :Inputs:
%
%   **image_names_or_keyword:**
%        A character/string keyword (see :Available Keywords: below)
%        identifying a registered image set, a string matrix or cell
%        array of image filenames to load, or an existing fmri_data /
%        atlas object (in which case names are extracted from the input).
%        NOTE: you will need to have the requested images on your MATLAB
%        path! Some are in the CANlab Neuroimaging_Pattern_Masks
%        repository, some in MasksPrivate, and other (unlisted) datasets
%        can be loaded if you have a load_<dataset>.m file in your path.
%
% :Optional Inputs:
%
%   **'noverbose':**
%        Suppress printing of all loaded image names. Default is to print
%        all image names.
%
%   **'verbose':**
%        Print loaded image names (default).
%
%   **'md5check':**
%        Perform md5 hash check if supported for the requested dataset.
%        If verbosity is enabled, md5 check results will be returned to
%        stdout. (Only honored by custom load_<dataset>.m functions in
%        other extension repositories.)
%
%   **'forcedl':**
%        Force download without prompting for permission if dataset is
%        missing. (Only honored by custom load_<dataset>.m functions in
%        other extension repositories.)
%
% :Outputs:
%
%   **image_obj:**
%        fmri_data object with the maps loaded.
%
%   **networknames:**
%        Cell array of names based on the image names or custom titles.
%
%   **imagenames:**
%        Cell array of names of images loaded.
%
% :Available Keywords:
%
%   The list below maps each keyword (or family of keywords) to the
%   underlying image set it loads. Keywords are matched case-sensitively.
%   Unrecognized strings are treated as filenames.
%
%   ::
%
%     Sample test datasets - one image per subject
%     --------------------------------------------------------------------
%       'list' : List of signatures (enter any keyword from list as input)
%                Note: returns table as 1st output instead of image_obj
%
%       'emotionreg' : N = 30 emotion regulation sample dataset from Wager et al. 2008.
%                      Each image is a contrast image for the contrast
%                      [reappraise negative vs. look negative].
%
%       'DPSP_hotwarm' :
%                      DPSP rejection study (Woo et al. 2014). Loads the
%                      Hot and Warm single-subject condition maps from
%                      Sample_datasets/DPSP_pain_rejection_participant_maps,
%                      applies a gray-matter mask, concatenates and
%                      removes empty voxels, sets +1/-1 effect-coded
%                      labels, and attaches subject id to the
%                      metadata_table. The returned object is ready
%                      to be passed (with .dat', .Y, and
%                      grp2idx(metadata_table.subj_id)) into xval_SVM,
%                      or into fmri_data.predict directly.
%
%       'DPSP_rejectorfriend' :
%                      As above but for the Rejector vs Friend social-
%                      rejection task (same Woo et al. 2014 dataset).
%                      Object ready for SVM classification.
%
%       'bmrk3', 'pain' : 33 participants, with brain responses to six levels of heat
%                         (non-painful and painful); 198 images = 33 subj x 6 levels.
%                         Built directly from the per-subject images that ship in
%                         CanlabCore/Sample_datasets/Woo_2015_PlosBio_BMRK3_pain_6levels,
%                         so no download is required.
%
%       'kragel18_alldata' : 270 subject maps from Kragel 2018;
%                            These are saved in
%                            kragel_2018_nat_neurosci_270_subjects_test_images.mat.
%                            If not found, will attempt to download from
%                            Neurovault using
%                            retrieve_neurovault_collection().
%
%     Sample test datasets - one image per trial (single trial datasets)
%     --------------------------------------------------------------------
%     A set of single-trial datasets for pain studies have been compiled
%     by Bogdan Petre and stored here:
%     https://github.com/canlab/canlab_single_trials
%
%     Each dataset has a name (e.g., 'nsf', 'exp', 'bmrk3pain'), and you
%     can enter any of these names as keywords, or 'all_single_trials' to
%     load all of them. The canlab_single_trials repo must be on your
%     MATLAB path. Each study file loads as an fmri_data object, with a
%     metadata_table field that stores trial info in a MATLAB table-class
%     object.
%
%     Single-trial datasets include:
%       'nsf' 'bmrk3pain' 'bmrk3warm' 'bmrk4' 'exp' 'ie' 'ie2' 'ilcp'
%       'romantic' 'scebl' 'stephan'
%
%     Each contains a single-trial object from a different study.
%
%     Parcellations and large-scale networks/patterns
%     --------------------------------------------------------------------
%       'bucknerlab' : 7 network parcellation from Yeo et al., cortex only.
%
%       'bucknerlab_wholebrain' : 7 networks in cortex, BG, cerebellum.
%
%       'bucknerlab_wholebrain_plus' : 7 networks in cortex, BG,
%                                      cerebellum + SPM Anatomy Toolbox
%                                      regions + brainstem.
%
%       'allengenetics' : Five maps from the Allen Brain Project human
%                         gene expression maps from Luke Chang
%                         (unpublished).
%
%       'bgloops', 'pauli' : 5 basal ganglia parcels and 5 associated
%                            cortical networks from Pauli et al. 2016.
%
%       'bgloops17', 'pauli17' : 17-parcel striatal regions only from
%                                Pauli et al. 2016.
%
%       'bgloops_cortex' : Cortical regions most closely associated with
%                          the Pauli 5-region striatal clusters.
%
%       'pet_nr_map', 'hansen22', 'pet', 'receptorbinding' :
%                          2022_Hansen_PET_tracer_maps, 30 maps with
%                          different combinations of tracers and
%                          neurotransmitter receptors.
%
%       'emometa', 'emotionmeta', '2015emotionmeta' :
%                          2015 Wager/Kang et al. Meta-analysis maps for
%                          5 basic categories: 'Anger' 'Disgust' 'Fear'
%                          'Happy' 'Sad'.
%
%       'marg' or 'transmodal' or 'principalgradient' :
%                          2016 PNAS Margulies
%                          MNI152NLin2009cAsym_margulies_grad1.nii.gz.
%
%       'margfsl' : MNI152NLin6Asym_margulies_grad1.nii.gz.
%
%       'transcriptomic_gradients' :
%                          Principal transcriptomic gradients from
%                          Hawrylycz et al. An anatomically comprehensive
%                          atlas of the adult human brain transcriptome.
%                          (2012) Nature; and Vogel et al. "Deciphering
%                          the functional specialization of whole-brain
%                          spatiomolecular gradients in the adult brain"
%                          (2024) PNAS.
%                          Example:
%                          [transcriptomic_grads transcriptomic_names] = ...
%                              load_image_set('transcriptomic_gradients');
%
%       'mito_maps' or 'mito' :
%                          Mitochondrial energetic-capacity maps (CI, CII,
%                          CIV, MitoD, MRC, TRC) from Mosharov/Picard et al.
%                          (2025) Nature. Returns an fmri_data (6 maps).
%
%       'pet_2027', 'pet_expanded', 'molecular_imaging' :
%                          2027_PET_tracers_molecular_imaging. 52 PET/SPECT
%                          tracer maps covering 29 targets (neurotransmitter
%                          receptors and transporters, synaptic density,
%                          inflammation, enzymes, metabolism). Expands
%                          'hansen22'. Z-scored; 0 = missing. The file ending
%                          in _original_units.mat holds source units.
%
%       'cytokine_mrna', 'chemokine_mrna', 'cytokines' :
%                          2027_Allen_cytokine_chemokine_mRNA. Cytokine and
%                          chemokine receptor gene expression from the Allen
%                          Human Brain Atlas (72 genes, abagen, interpolated
%                          within structure). See metadata_table.reliability.
%
%       'enigma', 'enigma_structural' :
%                          2027_ENIGMA_structural_meta_analyses. 31 maps of
%                          case-control effect sizes (cortical thickness or
%                          surface area, with subcortical volume) painted into
%                          the Desikan-Killiany atlas. Negative = smaller in
%                          cases. 0 = missing.
%
%       'enigma_all' :     All 185 ENIGMA Toolbox contrasts (2 mm), including
%                          subgroups, aging, asymmetry, and schizotypy.
%                          Effect size metrics differ; see metadata_table.
%                          Example:
%                          [obj, names] = load_image_set('enigma');
%                          obj.metadata_table
%
%     Surface / grayordinate (CIFTI) map sets  -> fmri_surface_data
%     --------------------------------------------------------------------
%       'hcp_ica15' / 'hcp_ica25' / 'hcp_ica50'  (aliases 'hcp15' etc.) :
%                          HCP resting-state group-ICA components in fs_LR-32k
%                          + subcortex grayordinate space (15, 25, or 50 maps).
%                          Example:  o = load_image_set('hcp_ica25');
%       'spectral_bases' : 200 spectral (Laplacian eigenmap) basis functions
%                          in HCP 91k grayordinate space.
%
%     'Signature' patterns and predictive models
%     --------------------------------------------------------------------
%       'list'     : Return list of signatures in a table.
%       'all'      : Load all signatures in table registry (see 'list').
%       'nps'      : Wager et al. 2013 Neurologic Pain Signature.
%       'vps'      : Krishnan et al. 2016 Vicarious Pain Signature.
%       'rejection': Woo et al. 2014 Romantic Rejection.
%       'siips'    : Woo et al. 2017 Stimulus intensity-independent pain
%                    Signature.
%       'pines'    : Chang et al. 2015 Picture-induced negative emotion
%                    Signature.
%       'gsr'      : Eisenbarth et al. 2016 Stress-induced skin
%                    conductance.
%       'hr'       : Eisenbarth et al. 2016 Stress-induced heart rate.
%       'multisensory' : Lopez-sola et al. 2016 Fibromyalgia multisensory
%                        pattern.
%       'fmpain'   : Lopez-sola et al. 2016 Fibromyalgia pain-period
%                    pattern.
%       'plspain'  : Kragel et al. 2018 PLS pain-related.
%       'cpdm'     : Geuter et al. 2020 multivariate mediation pain-related.
%
%       'npsplus'  : Wager lab published multivariate patterns:
%                    NPS (incl NPSpos & NPSneg), SIIPS, PINES, Romantic
%                    Rejection, VPS, more.
%
%       'painsig'  : NPS (incl NPSpos & NPSneg) and SIIPS only.
%
%       'fibromyalgia' : Patterns used to predict FM from Lopez Sola et al.:
%                        NPSp, FM-pain, FM-multisensory.
%
%       'guilt'    : A multivariate fMRI pattern related to guilt behavior.
%                    Yu, Koban et al. 2019, Cerebral Cortex.
%                    Yu_guilt_SVM_sxpo_sxpx_EmotionForwardmask.nii.gz.
%
%       'neurosynth', 'neurosynth_featureset1' :
%                    525 'Reverse inference' z-score maps from Tal
%                    Yarkoni's Neurosynth, unthresholded, 2013.
%
%       'neurosynth_topics_forwardinference',
%       'neurosynth_topics_reverseinference' :
%                    54 topic maps from Yarkoni & Poldrack 2014 topic
%                    modeling analysis. Selected from 100 topics for
%                    psychological relevance and given ChatGPT-based
%                    summary topic labels by Ke et al. 2024,
%                    Nat Neurosci.
%
%       'pain_cog_emo', 'kragel18' :
%                    Partial least squares maps for generalizable
%                    representations of pain, cog control, emotion. From
%                    Kragel et al. 2018, Nature Neuroscience.
%
%       'pain_pdm', 'pdm' :
%                    High-dimensional mediators of pain. 10 individual
%                    PDM maps and a combined PDM, which is a weighted
%                    combination of the 10. From Geuter et al. (2020)
%                    Cerebral Cortex (see cpdm above).
%
%       'kragelemotion' : 7 emotion-predictive models from
%                         Kragel & LaBar 2015.
%
%       'kragelschemas' : 20 visual emotion-schemas from Kragel et al.
%                         2019.
%
%       {'reddanCSplus' 'threat'} : Reddan et al. 2018 Neuron CS+ vs. CS-
%                                   classifier map.
%
%       'zhouvps' : Zhou et al. 2020 eLife generalized vicarious pain
%                   signature.
%
%       'multiaversive', 'mpa2' :
%                   Ceko et al. multiple predictive patterns for aversive
%                   experience: General, Mechanical pain, Aversive
%                   Sounds, Thermal pain, Visual aversive images.
%
%       'stroop'  : Silvestrini et al. 2020 Stroop-demand SVM.
%                   stroop_pattern_wani_121416.nii.
%
%       'ncs'     : Drug and food craving signature(s).
%                   Koban et al, Nature Neuroscience 2022.
%                   craving_wmapN99_boot10K_02-May-2022.img
%                   wmap_onlyDRUGS_l2nGM_N99_20220428.img
%                   wmap_onlyFOOD_l2nGM_N99_20220428.img
%
%       {'pifonem' 'fearofneckpain'} :
%                   Murillo .. Ashar J Pain 2026 - Picture Induced Fear
%                   of Neck Movement (PiFoneM). In ppl with acute and
%                   chronic whiplash, predicts fear of neck movements.
%
%       {'selfother' 'mentalizing'} :
%                   Acil et al. 2026 Nature Communications mentalizing
%                   signatures. Returns four maps in one fmri_data object:
%                   MS (overall mentalizing), MS_Self, MS_Other, and
%                   MS_SvO (Self vs. Other). Apply to L2-norm-rescaled
%                   single-subject contrasts.
%
% :Examples:
% ::
%
%     % Example 1: Load NPS (private) and several other signatures
%     % ----------------------------------------------------------------
%     imagenames = {'weights_NSF_grouppred_cvpcr.img' ...  % NPS
%         'Rating_Weights_LOSO_2.nii'  ...                 % PINES
%         'dpsp_rejection_vs_others_weights_final.nii' ... % rejection
%         'bmrk4_VPS_unthresholded.nii'};
%
%     [obj, netnames, imgnames] = load_image_set(imagenames);
%
%     % The above loads a subset of the same images as:
%     [obj, netnames, imgnames] = load_image_set('npsplus');
%
%     % Example 2: Apply the PLS signatures from Kragel et al. 2018 to
%     % the emotion regulation dataset
%     % ----------------------------------------------------------------
%     % Load PLS signatures from Kragel et al. 2018
%     [obj, names] = load_image_set('pain_cog_emo');
%     bpls_wholebrain = get_wh_image(obj, [8 16 24]);
%     names_wholebrain = names([8 16 24]);
%     bpls_subregions = get_wh_image(obj, [1:6 9:14 17:22]);
%     names_subregions = names([1:6 9:14 17:22]);
%
%     % Load test data: Emotion regulation from Wager et al. 2008
%     test_data_obj = load_image_set('emotionreg');
%
%     % Make plots
%     % Yellow: positive associations. Blue: Negative associations.
%     % Plot shows mean +- std. error for each pattern of interest
%     create_figure('Kragel Pain-Cog-Emo maps', 1, 2);
%     stats = image_similarity_plot(test_data_obj, 'average', 'mapset', ...
%         bpls_wholebrain, 'networknames', names_wholebrain, 'nofigure');
%     subplot(1, 2, 2)
%     stats = image_similarity_plot(test_data_obj, 'average', 'mapset', ...
%         bpls_subregions, 'networknames', names_subregions, 'nofigure');
%
% :See also:
%   - image_similarity_plot
%   - fmri_data
%   - load_atlas

% ..
%    Programmers' notes:
%    List dates and changes here, and author of changes
%
%   Tor: created, July 2016
%
%   2017/09/07 Stephan
%       - added (no)verbose option
%
%   2020/10/28 Tor
%       - Corrected error in Kragel270 all data thermal vs. visceral labels
%       switched.<Note: switched back as phil updated Neurovault order,
%       fixed another bug in study order saving in metadata table.
%
%   2020/11/10 Tor
%       - Corrected kragel270 image load to retrieve from Google drive.
%       Added more descriptive study name codes.
%
%   2023/01/23 Lukas
%       -   Added NCS craving signatures (Koban et al, Nature Neuroscience 2020)
% ..

% ..
% DEFAULTS AND INPUTS
% ..

docustom = 0;
verbose = 1;

% optional inputs with default values
% -----------------------------------

for i = 1:length(varargin)
    if ischar(varargin{i})
        switch varargin{i}
            
            case 'noverbose', verbose = 0;
                
            case 'verbose', verbose = 1;
                
            case 'md5check', continue; % only supported by custom functions in other extension repositories
                
            case 'forcedl', continue; % only supported by custom functions in other extension repositories.
                
            otherwise, warning(['Unknown input string option:' varargin{i}]);
        end
    end
end

if isa(image_names_or_keyword, 'fmri_data') || isa(image_names_or_keyword, 'atlas')
    % We already have images loaded - just get the names
    image_obj = image_names_or_keyword;
    imagenames = image_obj.image_names;
    networknames = format_strings_for_legend(imagenames);
    if iscolumn(networknames), networknames = networknames'; end
    
    return
    
elseif isa(image_names_or_keyword, 'image_vector')
    error('Load image set only tested for input fmri_data objects now.');
    
elseif iscell(image_names_or_keyword) || (ischar(image_names_or_keyword) && size(image_names_or_keyword, 1) > 1)
    % We have custom image input
    
    docustom = 1;
    
else
    % we have a standard named map set
    
    switch lower(image_names_or_keyword)
        
        case 'bucknerlab'
            [image_obj, networknames, imagenames] = load_bucknerlab_maps;
            networknames=networknames';
            
        case 'bucknerlab_wholebrain'
            
            [image_obj, networknames, imagenames] = load_bucknerlab_maps_wholebrain;
            networknames=networknames';
            
        case 'bucknerlab_wholebrain_plus'
            
            [image_obj, networknames, imagenames] = load_bucknerlab_wholebrain_plus_subctx;
            networknames=networknames';
            
        case {'nps', 'pines' 'vps', 'rejection', 'siips' 'hr' 'gsr' 'cpdm' 'fmpain' 'multisensory' 'plspain'}
            
            [image_obj, networknames, imagenames] = load_signature(image_names_or_keyword);
            
        case 'npsplus'
            [image_obj, networknames, imagenames] = load_npsplus;
            
        case 'painsig'
            [image_obj, networknames, imagenames] = load_painsig;
            
        case 'kragelemotion'
            [image_obj, networknames, imagenames] = load_kragelemotion;
            
        case 'kragelschemas'
            [image_obj, networknames, imagenames] = load_kragelschemas;
            
        case 'allengenetics'
            [image_obj, networknames, imagenames] = load_allengenetics;
            
        case {'emotionreg' 'emotionregulation'}
            [image_obj, networknames, imagenames] = load_emotion_reg_sample;

        case {'DPSP_hotwarm', 'dpsp_hotwarm'}
            [image_obj, networknames, imagenames] = load_DPSP_hotwarm;

        case {'DPSP_rejectorfriend', 'dpsp_rejectorfriend'}
            [image_obj, networknames, imagenames] = load_DPSP_rejectorfriend;
            
        case {'bgloops17', 'pauli17'}
            [image_obj, networknames, imagenames] = load_pauli_bg17;
            
        case {'bgloops', 'pauli'}
            [image_obj, networknames, imagenames] = load_pauli_bg;
            
        case {'bgloops_cortex', 'pauli_cortex'}
            [image_obj, networknames, imagenames] = load_pauli_bg_cortex;
            
        case {'pauli_subcortical'}
            [image_obj, networknames, imagenames] = load_pauli_subcortical;
            
        case {'fibromyalgia','fibro','fm'}
            [image_obj, networknames, imagenames] = load_fibromyalgia;
            
        case {'neurosynth', 'neurosynth_featureset1'}
            [image_obj, networknames, imagenames] = load_neurosynth_featureset1;
            
        case {'neurosynth_topics_forwardinference' 'neurosynth_topics_fi'}

            [image_obj, networknames, imagenames] = load_neurosynth_topics_fi;

        case {'neurosynth_topics_reverseinference' 'neurosynth_topics_ri'}

            [image_obj, networknames, imagenames] = load_neurosynth_topics_ri;

        case {'pain_cog_emo', 'kragel18'}
            [image_obj, networknames, imagenames] = load_kragel18;
            
        case {'pdm','pain_pdm'}
            [image_obj, networknames, imagenames] = load_pain_pdm;
            
        case {'bmrk3', 'pain'}
            [image_obj, networknames, imagenames] = load_bmrk3;

        case {'kragel270' 'kragel2018_alldata' 'kragel18_alldata' 'kragel18_testdata'}
            
            [image_obj, networknames, imagenames] = load_kragel18_alldata;
            
        case {'guilt', 'guilt_behavior'}
            
            [image_obj, networknames, imagenames] = load_guilt;
            
        case {'multiaversive', 'mpa2'}
            
            [image_obj, networknames, imagenames] = load_mpa2;
            
        case {'emometa' 'emotionmeta' '2015emotionmeta'}
            
            [image_obj, networknames, imagenames] = load_emotionmeta;

        case {'pet_nr_map', 'hansen22' 'pet' 'receptorbinding'}
            
            [image_obj, networknames, imagenames] = load_hansen22;

        case 'stroop'
            
            [image_obj, networknames, imagenames] = load_stroop;
            
        case 'ncs'
            
            [image_obj, networknames, imagenames] = load_ncs;
            
        case {'marg', 'transmodal', 'principalgradient'}
            
            [image_obj, networknames, imagenames] = load_marg;

        case {'transcriptomic_gradients'}
            [image_obj, networknames, imagenames] = load_transcriptomic_gradients;

        case {'margfsl'}
            
            [image_obj, networknames, imagenames] = load_margfsl;

        case {'pifonem', 'fearofneckpain'}

            [image_obj, networknames, imagenames] = load_pifonem;

        case {'selfother', 'mentalizing', 'acil_mentalizing'}

            [image_obj, networknames, imagenames] = load_selfother;

        % ---- Surface / grayordinate (CIFTI) map sets -> fmri_surface_data ----
        case {'hcp_ica15', 'hcp15', 'hcpica15'}
            [image_obj, networknames, imagenames] = load_hcp_groupica(15);

        case {'hcp_ica25', 'hcp25', 'hcpica25'}
            [image_obj, networknames, imagenames] = load_hcp_groupica(25);

        case {'hcp_ica50', 'hcp50', 'hcpica50'}
            [image_obj, networknames, imagenames] = load_hcp_groupica(50);

        case {'spectral_bases', 'hcp_bases', 'spectralbases'}
            [image_obj, networknames, imagenames] = load_spectral_bases;

        % ---- Volumetric map set -> fmri_data ----
        case {'mito_maps', 'mito', 'mitomaps'}
            [image_obj, networknames, imagenames] = load_mito_maps;

        case {'pet_2027', 'pet_expanded', 'molecular_imaging'}
            [image_obj, networknames, imagenames] = load_spatial_basis_object('2027_PET_tracers_molecular_imaging');

        case {'cytokine_mrna', 'chemokine_mrna', 'cytokines'}
            [image_obj, networknames, imagenames] = load_spatial_basis_object('2027_Allen_cytokine_chemokine_mRNA');

        case {'enigma', 'enigma_structural'}
            [image_obj, networknames, imagenames] = load_spatial_basis_object('2027_ENIGMA_structural_meta_analyses');

        case 'enigma_all'
            [image_obj, networknames, imagenames] = load_spatial_basis_object('2027_ENIGMA_structural_meta_analyses_all_contrasts', '2027_ENIGMA_structural_meta_analyses');

        case 'list'

            [networknames, imagenames] = deal({});

            % Build and PRINT a set of categorized tables (signatures first, then
            % person-level datasets, network/ICA/topic maps, surface/CIFTI sets,
            % gradient/basis maps, and meta-analysis/receptor maps). Returns a
            % struct whose fields are the individual tables.
            image_obj = list_image_sets('print');
            return

        otherwise
            % Try to load if we have a function name
            % This will be true for the single trial data (Bogdan Petre
            % repository) if you have it on your Matlab path
            
            if which(['load_', lower(image_names_or_keyword)])
                
                [image_obj, networknames, imagenames] = feval(['load_', lower(image_names_or_keyword)],...
                    'verbose', verbose, varargin{:});
                
            else
                % Try to load if it matches any in list
                
                table_list = list_signatures;
                
                wh = find(strcmp(image_names_or_keyword, table_list.keyword)); %#ok<*EFIND>
                
                if ~isempty(wh)
                    [image_obj, networknames, imagenames] = load_signature(image_names_or_keyword);
                    
                else
                    error('Unknown mapset keyword. If entering image names, use a cell array. Try ''list'' for a list of signatures');
                end
            end
            
    end % switch
    
end % custom or not

if docustom
    
    [image_obj, networknames, imagenames] = load_custom(image_names_or_keyword);
    
end

if verbose
    disp('Loaded images:');
    fprintf('%s\n', imagenames{:});
end

end % function



% -------------------------------------------------------------------------
% -------------------------------------------------------------------------
%
% Sub-functions
%
% -------------------------------------------------------------------------
% -------------------------------------------------------------------------


function imagenames = check_image_names_get_full_path(imagenames)

if ~iscell(imagenames), imagenames = cellstr(imagenames); end

% remove trailing commas indexing volume number from any 4-d image names
pat = ',\w*';
imagenames = regexprep(imagenames, pat, '');

for i = 1:length(imagenames)
    
    if exist(imagenames{i}, 'file')
        
        % do nothing. Sometimes which returns empty even though file
        % exists. Do not use which if returns empty. Otherwise, do.
        
        if ~isempty(which(imagenames{i}))
            imagenames{i} = which(imagenames{i});
        end
        
    else
        
        % check for .gz version; we entered .img/.nii but have .gz
        myimg = which(deblank([imagenames{i} '.gz']));
        
        if ~isempty(myimg)
            imagenames{i} = myimg;
        end
        
    end
    
    if ~exist(imagenames{i}, 'file')
        
        fprintf('CANNOT FIND IMAGES %s \n', imagenames{i})
        error('Exiting.');
        
    end
    
    
end

end % function



function image_obj = integer_coded_image_to_separate_images(image_obj)

u = unique(image_obj.dat);
u(u == 0) = [];
k = length(u);

newmaskdat = zeros(size(image_obj.dat, 1), k);

for i = 1:k  % breaks up into one map per image/network
    
    wh = image_obj.dat == i;
    
    newmaskdat(:, i) = double(wh);
    
    
end

image_obj.dat = newmaskdat;

end % function



function [image_obj, networknames, imagenames] = load_custom(imagenames)

% Load images, whatever they are
% ------------------------------------------------------------------------
if ~iscell(imagenames), imagenames = cellstr(imagenames); end

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose');  % loads images with spatial basis patterns

networknames = format_strings_for_legend(image_obj.image_names);

if iscolumn(networknames), networknames = networknames'; end

end  % function



% -------------------------------------------------------------------------
%
% Specific, named image sets
%
% -------------------------------------------------------------------------

function [image_obj, networknames, imagenames] = load_bucknerlab_maps

% Load Bucker Lab 1,000FC masks
% ------------------------------------------------------------------------

names = load('Bucknerlab_7clusters_SPMAnat_Other_combined_regionnames.mat');
img = which('rBucknerlab_7clusters_SPMAnat_Other_combined.img');

image_obj = fmri_data(img, [], 'noverbose');  % loads image with integer coding of networks

networknames = names.rnames(1:7); % cortex only
k = length(networknames);

newmaskdat = zeros(size(image_obj.dat, 1), k);

for i = 1:k  % breaks up into one map per image/network
    
    wh = image_obj.dat == i;
    
    %nvox(1, i) = sum(wh);
    
    newmaskdat(:, i) = double(wh);
    
    
end

image_obj.dat = newmaskdat;

imagenames = {img};
end  % function



function [image_obj, networknames, imagenames] = load_bucknerlab_maps_wholebrain

% Load Bucker Lab 1,000FC masks
% ------------------------------------------------------------------------

names = load('Bucknerlab_7clusters_SPMAnat_Other_combined_regionnames.mat');
img = which('rBucknerlab_7clusters_SPMAnat_Other_combined.img');

image_obj = fmri_data(img, [], 'noverbose');  % loads image with integer coding of networks

networknames = names.rnames(1:7);

k = length(networknames);       % cortex, striatum, cerebellum, same names

newmaskdat = zeros(size(image_obj.dat, 1), k);

% Cortex, BG, CBLM
for i = 1:7  % breaks up into one map per image/network
    
    wh = image_obj.dat == i;
    newmaskdat(:, i) = double(wh);
    
    wh = image_obj.dat == i + 7;
    newmaskdat(:, i) = newmaskdat(:, i) + double(wh);
    
    wh = image_obj.dat == i + 14;
    newmaskdat(:, i) = newmaskdat(:, i) + double(wh);
end

% ADD OTHER REGIONS
% *****


image_obj.dat = newmaskdat;

imagenames = {img};
end  % function




function [image_obj, networknames, imagenames] = load_bucknerlab_wholebrain_plus_subctx

% Load Bucker Lab 1,000FC masks
% ------------------------------------------------------------------------

names = load('Bucknerlab_7clusters_SPMAnat_Other_combined_regionnames.mat');
img = which('rBucknerlab_7clusters_SPMAnat_Other_combined.img');

image_obj = fmri_data(img, [], 'noverbose');  % loads image with integer coding of networks

networknames = names.rnames(1:7);

m = 5;                              % number of other regions
% Amy, Thal, Hy, Brainstem, Hippocampus
k = length(networknames) + m;       % cortex, striatum, cerebellum

newmaskdat = zeros(size(image_obj.dat, 1), k);

% Cortex, BG, CBLM
for i = 1:7  % breaks up into one map per image/network
    
    wh = image_obj.dat == i;
    newmaskdat(:, i) = double(wh);
    
    wh = image_obj.dat == i + 7;
    newmaskdat(:, i) = newmaskdat(:, i) + double(wh);
    
    wh = image_obj.dat == i + 14;
    newmaskdat(:, i) = newmaskdat(:, i) + double(wh);
end

% ADD OTHER REGIONS
% *****
% find hipp:
ishipp = ~cellfun(@isempty, strfind(names.rnames, 'Hipp'));
newmaskdat(:, end + 1) = double(any(image_obj.dat(:, ishipp), 2));


image_obj.dat = newmaskdat;

imagenames = {img};  % ***add to names
end  % function



function [image_obj, networknames, imagenames] = load_signature(keyword)

% Load one of a set of signatures in table (see function at bottom for
% table registry)

% ------------------------------------------------------------------------

table_list = list_signatures;

networknames = table_list.keyword';
imagenames = table_list.imagenames';

switch lower(keyword)
    case 'nps'
        wh = 1;
    case 'siips'
        wh = 4;
    case 'pines'
        wh = 5;
    case 'rejection'
        wh = 6;
    case 'vps'
        wh = 7;
    case 'gsr'
        wh = 9;
    case 'hr'
        wh = 10;
    case 'multisensory'
        wh = 11;
    case 'fmpain'
        wh = 12;
    case 'plspain'
        wh = 15;
    case 'cpdm'
        wh = 27;
    case 'vifs'
        wh = 43;
        
    otherwise
        wh = find(strcmp(keyword, table_list.keyword));
        
end

if isempty(wh)
    
    error('Only some signature keywords are implemented in load_image_set, and the one you entered is invalid. Try ''npsplus''');
    
end

imagenames = check_image_names_get_full_path(imagenames(wh));

image_obj = fmri_data(imagenames, [], 'noverbose', 'sample2mask');  % loads images with spatial basis patterns

networknames = networknames(wh);

end  % function


function [image_obj, networknames, imagenames] = load_all(varargin)

% Load all signatures
% ------------------------------------------------------------------------

table_list = list_signatures;

networknames = table_list.keyword';
imagenames = table_list.imagenames';

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose', 'sample2mask');  % loads images with spatial basis patterns

end  % function


function [image_obj, networknames, imagenames] = load_npsplus

% Load NPS, PINES, Rejection, VPS, more
% ------------------------------------------------------------------------

networknames = {'NPS' 'NPSpos' 'NPSneg' 'SIIPS' 'PINES' 'Rejection' 'VPS' 'VPS_nooccip' 'GSR' 'Heart' ...
    'FM-Multisens' 'FM-pain' 'Empathic_Care' 'Empathic_Dist'};

imagenames = {'weights_NSF_grouppred_cvpcr.img' ...     % Wager et al. 2013 NPS   - somatic pain
    'NPSp_Lopez-Sola_2017_PAIN.img' ...                 % 2017 Lopez-Sola positive NPS regions only
    'NPSn_Lopez-Sola_2017_PAIN.img' ...                 % 2017 Lopez-Sola negative NPS regions only, excluding visual
    'nonnoc_v11_4_137subjmap_weighted_mean.nii' ...     % Woo 2017 SIIPS - stim-indep pain
    'Rating_Weights_LOSO_2.nii'  ...                    % Chang 2015 PINES - neg emo
    'dpsp_rejection_vs_others_weights_final.nii' ...    % Woo 2014 romantic rejection
    'bmrk4_VPS_unthresholded.nii' ...                   % Krishnan 2016 Vicarious pain VPS
    'Krishnan_2016_VPS_bmrk4_Without_Occipital_Lobe.nii' ... % Krishnan 2016 no occipital
    'ANS_Eisenbarth_JN_2016_GSR_pattern.img' ...        % Eisenbarth 2016 autonomic - GSR
    'ANS_Eisenbarth_JN_2016_HR_pattern.img' ...         % Eisenbarth 2016 autonomic - heart rate (HR)
    'FM_Multisensory_wholebrain.nii' ...                % 2017 Lopez-Sola fibromyalgia
    'FM_pain_wholebrain.nii' ...                        % 2017 Lopez-Sola fibromyalgia
    'Ashar_2017_empathic_care_marker.nii' ...           % 2017 Ashar et al. Empathic care and distress
    'Ashar_2017_empathic_distress_marker.nii'};

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose', 'sample2mask');  % loads images with spatial basis patterns

end  % function


function [image_obj, networknames, imagenames] = load_painsig

% Load pain signatures
% ------------------------------------------------------------------------

networknames = {'NPS' 'NPSpos' 'NPSneg' 'SIIPS'};

imagenames = {'weights_NSF_grouppred_cvpcr.img' ...     % Wager et al. 2013 NPS   - somatic pain
    'NPSp_Lopez-Sola_2017_PAIN.img' ...                 % 2017 Lopez-Sola positive NPS regions only
    'NPSn_Lopez-Sola_2017_PAIN.img' ...                 % 2017 Lopez-Sola negative NPS regions only, excluding visual
    'nonnoc_v11_4_137subjmap_weighted_mean.nii'};    % Woo 2017 SIIPS - stim-indep pain

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose', 'sample2mask');  % loads images with spatial basis patterns

end  % function


function [image_obj, networknames, imagenames] = load_kragel18(varargin)
% Load NPS, PINES, Rejection, VPS,
% ------------------------------------------------------------------------

domains = {'Pain' 'Cognitive Control' 'Negative Emotion'};
rois = {'pMCC' 'aMCC' 'pACC' 'sgACC' 'vmPFC' 'dMFC' 'MFC' 'Wholebrain'};

networknames = {'Pain pMCC' 'Pain aMCC' 'Pain pACC' 'Pain sgACC' 'Pain vmPFC' 'Pain dMFC' 'Pain MFC' 'Pain Wholebrain' ,...
    'Cog pMCC' 'Cog aMCC' 'Cog pACC' 'Cog sgACC' 'Cog vmPFC' 'Cog dMFC' 'Cog MFC' 'Cog Wholebrain',...
    'Emo pMCC' 'Emo aMCC' 'Emo pACC' 'Emo sgACC' 'Emo vmPFC' 'Emo dMFC' 'Emo MFC' 'Emo Wholebrain'};
imagenames=cell(21,1);
cs=0;
for d=1:length(domains)
    for r=1:length(rois)
        cs=cs+1;
        imagenames{cs} = ['bPLS_' rois{r} '_' strrep(domains{d}, ' ', '_') '.nii'];
    end
end

% for i=1:length(imagenames) %preserve order..
% imagenames{i} = which(imagenames{i});
% end

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose', 'sample2mask');  % loads images with spatial basis patterns

end  % function



function [image_obj, networknames, imagenames] = load_kragelemotion(varargin)

% Load Kragel 2015 emotion maps
% ------------------------------------------------------------------------

networknames = {'Amused' 'Angry' 'Content' 'Fearful' 'Neutral' 'Sad' 'Surprised'};

imagenames = { ...
    'mean_3comp_amused_group_emotion_PLS_beta_BSz_10000it.img' ...
    'mean_3comp_angry_group_emotion_PLS_beta_BSz_10000it.img' ...
    'mean_3comp_content_group_emotion_PLS_beta_BSz_10000it.img' ...
    'mean_3comp_fearful_group_emotion_PLS_beta_BSz_10000it.img' ...
    'mean_3comp_neutral_group_emotion_PLS_beta_BSz_10000it.img' ...
    'mean_3comp_sad_group_emotion_PLS_beta_BSz_10000it.img' ...
    'mean_3comp_surprised_group_emotion_PLS_beta_BSz_10000it.img'};

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose');  % loads images with spatial basis patterns

end % function


function [image_obj, networknames, imagenames] = load_kragelschemas(varargin)

% Load Kragel 2019 emotion maps
% ------------------------------------------------------------------------

networknames = {'Adoration'	'Aesthetic Appreciation' 'Amusement' 'Anxiety'	'Awe'	'Boredom'	'Confusion'  'Craving'		'Disgust'	'Empathic Pain'	'Entrancement'		'Excitement'	'Fear'	'Horror'	'Interest'	'Joy'	'Romance'	'Sadness'	  'Sexual Desire'	'Surprise'};
s=dir(which('PLS_betas_Adoration.nii.gz'));
all_imgs=dir([s.folder filesep '*.gz']);
imagenames={all_imgs(:).name}';

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose');  % loads images with spatial basis patterns

end % function




function [image_obj, networknames, imagenames] = load_guilt(varargin)

% Load Yu 2019 CerCtx map
% ------------------------------------------------------------------------

networknames = {'Guilt_behavior'};

imagenames = {'Yu_guilt_SVM_sxpo_sxpx_EmotionForwardmask.nii'};

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose');  % loads images with spatial basis patterns

end % function


function [image_obj, networknames, imagenames] = load_allengenetics

% Load Allen Brain Atlas project human genetic maps (from Luke Chang)
% ------------------------------------------------------------------------

networknames = {'5HT' 'Opioid' 'Dopamine' 'NEalpha' 'NEbeta'};

imagenames = { ...
    'Serotonin.nii' ...
    'Opioid.nii' ...
    'Dopamine.nii' ...
    'AdrenoAlpha.nii' ...
    'AdrenoBeta.nii' ...
    };

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose');  % loads images with spatial basis patterns

end % function




function [image_obj, networknames, imagenames] = load_emotion_reg_sample

% Load Wager et al. 2008 Emotion Regulation sample dataset
% ------------------------------------------------------------------------

% myfile = which('con_00810001.img');
% mydir = fileparts(myfile);

myfile = which('Wager_2008_emo_reg_vs_look_neg_contrast_images.nii.gz');

if isempty(myfile)
    myfile = which('Wager_2008_emo_reg_vs_look_neg_contrast_images.nii');
end

if isempty(myfile)
    disp('Uh-oh! I can''t find the data.')
else
    % found data ok
end

% imagenames = filenames(fullfile(mydir, 'con_008100*img'));
%
% imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(myfile, [], 'noverbose');  % loads images

imagenames = image_obj.fullpath;
imagenames = check_image_names_get_full_path(imagenames);

networknames = format_strings_for_legend(image_obj.image_names);

if length(networknames) == 1 % 4-d, expand
    
    networknames = repmat(networknames, size(image_obj.dat, 2), 1);
    
end

% load metadata if we can find it
metadatafilename = 'Wager_2008_emo_reg_vs_look_neg_metadata_table.mat';
if exist(metadatafilename, 'file')
    tmp = load(metadatafilename);
    image_obj.metadata_table = tmp.metadata_table;
end

end % function






function [image_obj, networknames, imagenames] = load_pauli_bg(varargin)

% Load Pauli et al. 2016 basal ganglia 5-cluster solution
% ------------------------------------------------------------------------

networknames = {'Post. Caudate (Cp)' 'Ant. Putamen (Pa)' 'Ant. Caudate (Ca)' 'Ventral striatum (VS)' 'Post. Putamen (PP)'};

imagenames = {'Pauli_bg_cluster_mask_5.nii'};
imagenames = check_image_names_get_full_path(imagenames);

% load image with integer coding of networks
image_obj = fmri_data(imagenames, [], 'noverbose');

% Break up into one image per region
% -------------------------------------------------
image_obj = integer_coded_image_to_separate_images(image_obj);


end % function



function [image_obj, networknames, imagenames] = load_pauli_bg17(varargin)

% Load Pauli et al. 2016 basal ganglia 17-cluster solution (no labels
% given in the paper)
% ------------------------------------------------------------------------
networknames = {'cluster 1','cluster 2','cluster 3','cluster 4','cluster 5','cluster 6',...
    'cluster 7','cluster 8','cluster 9','cluster 10','cluster 11','cluster 12','cluster 13',...
    'cluster 14','cluster 15','cluster 16','cluster 17',};

imagenames = {'Pauli_bg_cluster_mask_17.nii'};
imagenames = check_image_names_get_full_path(imagenames);

% load image with integer coding of networks
image_obj = fmri_data(imagenames, [], 'noverbose');

% Break up into one image per region
% -------------------------------------------------
image_obj = integer_coded_image_to_separate_images(image_obj);


end % function


function [image_obj, networknames, imagenames] = load_pauli_subcortical(varargin)

% Load Pauli et al. 2016 basal ganglia 17-cluster solution (no labels
% given in the paper)
% ------------------------------------------------------------------------
networknames = {'Pu' 'Ca' 'NAC' 'EXA' 'GPe' 'GPi' 'VeP' 'VTA' 'SNc' 'SNr' 'PBP' 'RN' 'HTH' 'STH' 'HN' 'MN'};

imagenames = {'pauli_subcortical.nii'};
imagenames = check_image_names_get_full_path(imagenames);

% load image with integer coding of networks
image_obj = fmri_data(imagenames, [], 'noverbose');

% Break up into one image per region
% -------------------------------------------------


end % function



function [image_obj, networknames, imagenames] = load_pauli_bg_cortex(varargin)

% Load Pauli et al. 2016 basal ganglia 5-cluster solution
% ------------------------------------------------------------------------
imagenames = {'Pauli_bg_nb_param_rank_fst_Cp.nii' ...
    'Pauli_bg_nb_param_rank_fst_Pa.nii' ...
    'Pauli_bg_nb_param_rank_fst_Ca.nii' ...
    'Pauli_bg_nb_param_rank_fst_VS.nii' ...
    'Pauli_bg_nb_param_rank_fst_Pp.nii' ...
    };

networknames = {'Post. Caudate (Cp)' 'Ant. Putamen (Pa)' 'Ant. Caudate (Ca)' 'Ventral striatum (VS)' 'Post. Putamen (PP)'};

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose');

end % function



function [image_obj, networknames, imagenames] = load_fibromyalgia(varargin)

% Load Lopez Sola et al. 2017 neural classifier maps
% ------------------------------------------------------------------------
imagenames = {'FM_pain_wholebrain.nii' ...
    'FM_Multisensory_wholebrain.nii' ...
    'rNPS_fdr_pospeaks_smoothed.img' };

networknames = {'FM-pain' 'FM-multisensory' 'NPSp'};

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose');

end % function



function [image_obj, networknames, imagenames] = load_csplus(varargin)

% Load Reddan et al. 2018 Neuron CS+ vs. CS- classifier map
% ------------------------------------------------------------------------
imagenames = {'IE_ImEx_Acq_Threat_SVM_nothresh.nii.gz'};

networknames = {'Reddan18CSplus_vs_CSminus'};

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose');

end % function



function [image_obj, networknames, imagenames] = load_zhouvps(varargin)

% Load Zhou et al. 2020 eLife generalized vicarious pain signature
% ------------------------------------------------------------------------
imagenames = {'General_vicarious_pain_pattern_unthresholded.nii'};

networknames = {'ZhouVPS'};

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose');

end % function



function [image_obj, networknames, imagenames] = load_pain_pdm


% Load Geuter et al. 2018 high-dimensional pain mediator map (PDM)
% ------------------------------------------------------------------------
imagenames = {'Geuter_2020_cPDM_combined_pain_map.nii' 'All_PDM10_unthresholded.nii'};

networknames = {'GeuterPaincPDM','PDM1','PDM2','PDM3','PDM4','PDM5','PDM6','PDM7','PDM8','PDM9','PDM10'};

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose');

end % function


% ------------------------------------------------------------------------
% CEKO MPA2 PREDICTIVE MODELS
% ------------------------------------------------------------------------

function [image_obj, networknames, imagenames] = load_mpa2


% Load MPA2 Ceko patterns - multiaversive
% ------------------------------------------------------------------------
imagenames = {'General_bplsF_unthr.nii'
    'Mechanical_bplsF_unthr.nii'
    'Thermal_bplsF_unthr.nii'
    'Sound_bplsF_unthr.nii'
    'Visual_bplsF_unthr.nii'};

networknames = {'General aversive' 'Mech pain' 'Thermal pain' 'Aversive Sound' 'Aversive Visual'};

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose');

end % function



% ------------------------------------------------------------------------
% PET TRACERS
% ------------------------------------------------------------------------
function [image_obj, networknames, imagenames] = load_hansen22
% datfilename = 'Hansen_2022_PET_tracer_maps_masked.mat';
datfilename = 'Hansen_2022_PET_tracer_maps_masked_combined.mat';

fullfilename = which(datfilename);    

load(fullfilename)
% image_obj=obj_masked_zscored;
image_obj = obj_masked_zscored_averaged;
imagenames = image_obj.image_names;
imagenames = cellstr(imagenames);
networknames = image_obj.metadata_table(:, 1);

networknames = networknames.target'; % format to cell for uniformity with other map sets

end % function


% ------------------------------------------------------------------------
% Stroop
% ------------------------------------------------------------------------
function [image_obj, networknames, imagenames] = load_stroop

imagenames = {'stroop_pattern_wani_121416.nii'}    ;

networknames = {'Stroop'};

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose');
    
end % function


function [image_obj, networknames, imagenames] = load_ncs

% Load NCS craving signatures
% ------------------------------------------------------------------------

networknames = {'NCS' 'NCSdrugs' 'NCSfood'};

imagenames = {'craving_wmapN99_boot10K_02-May-2022.img' ...
    'wmap_onlyDRUGS_l2nGM_N99_20220428.img' ...
    'wmap_onlyFOOD_l2nGM_N99_20220428.img'};    % Koban et al Nat Neurosci 2022

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose');  % loads images with spatial basis patterns

end  % function


% Load PiFoneM
% ------------------------------------------------------------------------

function [image_obj, networknames, imagenames] = load_pifonem

networknames = {'pifonem'};

imagenames = {'PiFoneM_unthresholded.nii'};

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose');  % loads images with spatial basis patterns

end  % function


% Load Self/Other Mentalizing signatures (Acil et al. 2026, Nat Comms)
% ------------------------------------------------------------------------

function [image_obj, networknames, imagenames] = load_selfother

networknames = {'MS', 'MS_Self', 'MS_Other', 'MS_SvO'};

imagenames = {
    'Mentalization_Boot_Unthr_11-Jun-2024.nii'
    'Self_Boot_Unthr_11-Jun-2024.nii'
    'Other_Boot_Unthr_11-Jun-2024.nii'
    'SvO_Boot_Unthr_11-Jun-2024.nii'
    };

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose');

end  % function

% ------------------------------------------------------------------------
% WAGER KANG 2015 EMOTION CATEGORY META-ANALYSIS
% ------------------------------------------------------------------------
function [image_obj, networknames, imagenames] = load_emotionmeta

imagenames =     {'Wager_Kang_PlosCB_emometa_2015_anger.nii.gz'  
    'Wager_Kang_PlosCB_emometa_2015_disgust.nii.gz'
    'Wager_Kang_PlosCB_emometa_2015_fear.nii.gz'   
    'Wager_Kang_PlosCB_emometa_2015_happy.nii.gz'  
    'Wager_Kang_PlosCB_emometa_2015_sad.nii.gz'}    ;

networknames = {'Anger' 'Disgust' 'Fear' 'Happy' 'Sad'};

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose');

end % function


% ------------------------------------------------------------------------
% Margulies 2016 PNAS principal gradient 1
% ------------------------------------------------------------------------
function [image_obj, networknames, imagenames] = load_marg

imagenames =     {'MNI152NLin2009cAsym_margulies_grad1.nii.gz'};

networknames = {'PrincipalGradient1'};

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose');

end % function

% ------------------------------------------------------------------------
% Margulies 2016 PNAS principal gradient 1
% ------------------------------------------------------------------------
function [image_obj, networknames, imagenames] = load_margfsl

imagenames =     {'MNI152NLin6Asym_margulies_grad1.nii.gz'};

networknames = {'PrincipalGradient1'};

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose');

end % function


% ------------------------------------------------------------------------
% 2012 Allen Brain Project transcriptomic_gradients
% ------------------------------------------------------------------------
function [image_obj, networknames, imagenames] = load_transcriptomic_gradients

imagenames =     {'transcriptomic_gradients_MNI152NLin6Asym.nii.gz'};

networknames = {'Allen_genePC1' 'Allen_genePC2' 'Allen_genePC3'};

imagenames = check_image_names_get_full_path(imagenames);

image_obj = fmri_data(imagenames, [], 'noverbose');

end % function


% ------------------------------------------------------------------------
% Surface / grayordinate (CIFTI) map sets -> fmri_surface_data
% ------------------------------------------------------------------------

function [image_obj, networknames, imagenames] = load_hcp_groupica(ncomp)
% HCP group-ICA resting-state components (fs_LR-32k + subcortex grayordinates).
% ncomp is 15, 25, or 50. Returns an fmri_surface_data with one map per component.
fname = sprintf('hcp_d%d_ICs.dscalar.nii', ncomp);
fullname = which(fname);
if isempty(fullname)
    error('load_image_set:hcpica', ['Cannot find %s on the path. Add the ' ...
        'Neuroimaging_Pattern_Masks repo (spatial_basis_functions/hcp_groupICAs).'], fname);
end
image_obj = fmri_surface_data(fullname);
n = size(image_obj.dat, 2);
networknames = arrayfun(@(k) sprintf('IC%d', k), 1:n, 'UniformOutput', false);
imagenames = {fullname};
end % function


function [image_obj, networknames, imagenames] = load_spectral_bases
% 200 spectral (Laplacian eigenmap) basis functions in HCP 91k grayordinate space.
fname = 'spectral_bases_200.dscalar.nii';
fullname = which(fname);
if isempty(fullname)
    error('load_image_set:spectralbases', ['Cannot find %s on the path. Add the ' ...
        'Neuroimaging_Pattern_Masks repo (spatial_basis_functions/hcp_91k).'], fname);
end
image_obj = fmri_surface_data(fullname);
n = size(image_obj.dat, 2);
networknames = arrayfun(@(k) sprintf('Basis%d', k), 1:n, 'UniformOutput', false);
imagenames = {fullname};
end % function


% ------------------------------------------------------------------------
% Mitochondrial profile maps (volumetric) -> fmri_data
% ------------------------------------------------------------------------

function [image_obj, networknames, imagenames] = load_mito_maps
% Mitochondrial energetic-capacity maps (Mosharov/Picard 2025 Nature): six maps
% (CI, CII, CIV, MitoD, MRC, TRC). Loaded from the bundled fmri_data object.
fname = 'mito_maps.mat';
fullname = which(fname);
if isempty(fullname)
    error('load_image_set:mitomaps', ['Cannot find %s on the path. Add the ' ...
        'Neuroimaging_Pattern_Masks repo (spatial_basis_functions/mitochondrial_profile_maps).'], fname);
end
S = load(fullname);
image_obj = S.obj;                       % fmri_data with 6 maps
if isfield(S, 'names') && ~isempty(S.names)
    networknames = S.names(:)';
else
    networknames = {'CI' 'CII' 'CIV' 'MitoD' 'MRC' 'TRC'};
end
imagenames = {fullname};
end % function


% ------------------------------------------------------------------------
% Spatial basis function sets saved as a complete fmri_data object
% ------------------------------------------------------------------------

function [image_obj, networknames, imagenames] = load_spatial_basis_object(setname, foldername)
% Load <setname>.mat, which holds a variable named obj with a complete
% metadata_table and short labels in obj.additional_info.labels.
% foldername: folder in spatial_basis_functions, if it differs from setname.
if nargin < 2, foldername = setname; end
fname = [setname '.mat'];
fullname = which(fname);
if isempty(fullname)
    error('load_image_set:spatialbasis', ['Cannot find %s on the path. Add the ' ...
        'Neuroimaging_Pattern_Masks repo (spatial_basis_functions/%s).'], fname, foldername);
end
S = load(fullname, 'obj');
image_obj = S.obj;
networknames = image_obj.additional_info.labels(:)';
imagenames = {fullname};
end % function


% ------------------------------------------------------------------------
% NEUROSYNTH
% ------------------------------------------------------------------------


function [image_obj, networknames, imagenames] = load_neurosynth_featureset1

% Load Yarkoni_2013_Neurosynth_featureset1
% ------------------------------------------------------------------------

datfilename = 'Yarkoni_2013_Neurosynth_featureset1.mat';
fullfilename = which('Yarkoni_2013_Neurosynth_featureset1.mat');

if isempty(fullfilename)
    disp('Cannot find required data image file.')
    fprintf('Find and add the file %s to your Matlab path.', datfilename);
    error('Exiting');
end

% Generic load fmri_data object with error checking
image_obj = [];
tmpstruct = load(fullfilename);

N = fieldnames(tmpstruct);

for i = 1:length(N)
    if isa(tmpstruct.(N{i}), 'fmri_data')
        image_obj = tmpstruct.(N{i});
    end
end
if isempty(image_obj)
    fprintf('File %s does not contain any fmri_data objects.', datfilename);
    error('Exiting');
end

imagenames = cellstr(image_obj.image_names);

networknames = imagenames';
networknames = cellfun(@(x) strrep(x, '_pFgA_z.nii', ''), networknames, 'UniformOutput', false);

end % function

% ------------------------------------------------------------------------
% Neurosynth topic maps - forward inference 
% ------------------------------------------------------------------------
function [image_obj, networknames, imagenames] = load_neurosynth_topics_fi

ns = load(which('neurosynth_data_obj.mat'));

image_obj = ns.topic_obj_forwardinference;

networknames = ns.topic_obj_forwardinference.metadata_table.("Topic name_Summary")';

imagenames = cellstr(image_obj.image_names);

end % function


% ------------------------------------------------------------------------
% Neurosynth topic maps - reverse inference 
% ------------------------------------------------------------------------
function [image_obj, networknames, imagenames] = load_neurosynth_topics_ri

ns = load(which('neurosynth_data_obj.mat'));

image_obj = ns.topic_obj_reverseinference;

networknames = image_obj.metadata_table.("Topic name_Summary")';

imagenames = cellstr(image_obj.image_names);

end % function

            



% ------------------------------------------------------------------------
% BMRK3
% ------------------------------------------------------------------------


function [image_obj, networknames, imagenames] = load_bmrk3 %#ok<*STOUT>

% Builds the BMRK3 6-levels pain dataset object directly from the per-subject
% images that ship in CanlabCore/Sample_datasets, so it no longer depends on
% the separately-distributed bmrk3_6levels_pain_dataset.mat. The resulting
% object is identical (voxel data, .Y, and .metadata_table) to that .mat file.
%
% 33 participants x 6 heat levels (44.3-49.3 C) = 198 images. Each subject has
% one 4-D .nii.gz with 6 volumes (ascending temperature). The companion file
% bmrk3_6levels_metadata.mat holds per-subject subject_id, temperatures,
% ratings, and the image file names.

metafile = which('bmrk3_6levels_metadata.mat');

if isempty(metafile)
    error(['Cannot find bmrk3_6levels_metadata.mat on the path.\n' ...
        'It ships in CanlabCore/Sample_datasets/Woo_2015_PlosBio_BMRK3_pain_6levels.\n' ...
        'Make sure CanlabCore (with subfolders) is on your MATLAB path.']); %#ok<*SPERR>
end

md = load(metafile);
datadir = fileparts(metafile);

% Resolve the per-subject image files in the local Sample_datasets folder.
% The names stored in the metadata may carry an unrelated absolute-path
% prefix, so keep only the file name and prepend the local folder.
nsubj = numel(md.single_trial_image_names);
names = cell(nsubj, 1);
for i = 1:nsubj
    [~, nm, ext] = fileparts(md.single_trial_image_names{i});
    names{i} = fullfile(datadir, [nm ext]);
end

% Load all subjects (each a 4-D image with 6 volumes -> 198 images total)
% within the standard brain mask, reproducing the original dataset object.
image_obj = fmri_data(names, which('brainmask.nii'), 'noverbose');
image_obj = remove_empty(image_obj);

% Attach metadata, concatenating the per-subject cells in subject order
subject_id   = cat(1, md.subject_id{:});
temperatures = cat(1, md.temperatures{:});
ratings      = cat(1, md.ratings{:});

image_obj.Y = ratings;
image_obj.metadata_table = table(subject_id, temperatures, ratings, ...
    'VariableNames', {'subject_id', 'temperature', 'rating'});

image_obj.additional_info = struct('subject_id', subject_id, 'temperatures', temperatures);
image_obj.additional_info.references = { ...
    'Wager, T.D., et al. (2013). An fMRI-Based Neurologic Signature of Physical Pain. New England Journal of Medicine, 368:1388-1397 (Study 2).', ...
    'Woo, C.-W., Roy, M., Buhle, J. T. & Wager, T. D. (2015). Distinct brain systems mediate the effects of nociceptive input and self-regulation on pain. PLoS Biology, 13(1): e1002036.', ...
    'Lindquist, M. A., et al. (2015). Group-Regularized Individual Prediction: Theory and Application to Pain. NeuroImage.'};

image_obj.source_notes = 'BMRK3 dataset from CANlab, PI Tor Wager';
image_obj.dat_descrip = ['.dat contains 6 images per participant, activation estimates during heat on L arm ' ...
    'from level 1(44.3 degrees C) to level 6(49.3), in 1 degree increments.'];

for i = 1:size(image_obj.dat, 2)
    networknames{1, i} = sprintf('Subj%03d_%02dDegreesC', subject_id(i), temperatures(i)); %#ok<*AGROW>
end

imagenames = networknames';

descriptives(image_obj);
disp('Temperature data in image_obj.additional_info.temperatures');
disp('Pain ratings in image_obj.Y');

end

% ------------------------------------------------------------------------
% KRAGEL270
% ------------------------------------------------------------------------


function [image_obj, networknames, imagenames] = load_kragel18_alldata

myfile = which('kragel_2018_nat_neurosci_270_subjects_test_images.mat');
if exist(myfile, 'file')
    
    fprintf('Loading %s\n', myfile);
    load(myfile,'data_obj')
    
    image_obj = data_obj;
    networknames = data_obj.additional_info;
    
    if isempty(data_obj.metadata_table)
        error('You have an old file %s\nmetadata_table is empty. Consider removing and rerunning load_image_set to re-download.', myfile);
    end
    
    imagenames = data_obj.metadata_table.imagenames;
    
else
    % Load the files from disk, and clean up downloaded files
    
    fprintf('Did not find %s on path.\nUsing retrieve_neurovault_collection() to download collection 3324\n', 'kragel_2018_nat_neurosci_270_subjects_test_images.mat');
    
    try
        % This is not working for some computers/maybe things have changed
        % with the API. if it fails, try direct download from Dropbox
        
        files_on_disk = retrieve_neurovault_collection(3324);
        data_obj = fmri_data(files_on_disk);
        data_obj = enforce_variable_types(data_obj);
        
        % clean up
        try
            for i = 1:length(files_on_disk), delete(files_on_disk{i}); end
            % remove non-gzipped files just in case
            for i = 1:length(files_on_disk), delete(files_on_disk{i}(1:end-3)); end
            rmdir('3324');
        catch
            disp('Failed to clean up and remove files after download. Check files.')
        end
        
        % resort files/images in order
        labels=regexp(files_on_disk,'Study\d+', 'match');
        labels = cat(1, labels{:});
        labels = strrep(labels, 'Study' ,'');
        for i = 1:length(labels), labels{i} = str2num(labels{i}); end % extract numbers from text
        labels = cat(1, labels{:});
        
        subj=regexp(files_on_disk,'Subject\d+', 'match');
        subj = cat(1, subj{:});
        subj = strrep(subj, 'Subject' ,'');
        for i = 1:length(subj), subj{i} = str2num(subj{i}); end %#ok<*ST2NM> % extract numbers from text
        subj = cat(1, subj{:});
        
        nums = 1000 * labels + subj;
        [~, wh_sort] = sort(nums, 'ascend');
        
        files_on_disk = files_on_disk(wh_sort);
        
        data_obj.dat = data_obj.dat(:, wh_sort);
        data_obj.image_names = data_obj.image_names(wh_sort, :);
        data_obj.fullpath = data_obj.fullpath(wh_sort, :);
        
        % label the images
        sorted_study_labels = labels(wh_sort);
        
        Studynumber = sorted_study_labels;
        Orig_Studynumber = labels;
        
        % imagenames will become text labels
        [imagenames, Domain, Subdomain, StudyCodes] = deal(cell(size(labels)));
        
        networknames = {'ThermalPain1' 'ThermalPain2' 'VisceralPain1' 'VisceralPain2' 'MechanicalPain1' 'MechanicalPain2' ...
            'Cog WM1' 'Cog WM2' 'Cog Inhib1' 'Cog Inhib2' 'Cog RespSel1' 'Cog RespSel2' ...
            'Emotion_Aversiveimages1' 'Emotion_Aversiveimages2' 'Emotion_Rejection1' 'Emotion_VicariousPain2' 'Emotion_AversiveSound1' 'Emotion_AversiveSound2'};
        
        domains = {'Pain' 'Pain' 'Pain' 'Pain' 'Pain' 'Pain' ...
            'Cog_control' 'Cog_control' 'Cog_control' 'Cog_control' 'Cog_control' 'Cog_control' ...
            'Neg_Emotion' 'Neg_Emotion' 'Neg_Emotion' 'Neg_Emotion' 'Neg_Emotion' 'Neg_Emotion'};
        
        subdomains = {'Thermal' 'Thermal' 'Visceral' 'Visceral' 'Mechanical' 'Mechanical' ...
            'WorkingMem' 'WorkingMem' 'Inhibition' 'Inhibition' 'ResponseSelect' 'ResponseSelect' ...
            'Images' 'Images' 'Social' 'Social' 'Sounds' 'Sounds'};
        
        studycodes = {'Atlas_2010_EXP' 'Wager_2013_BMRK3' 'Kano_2017_Rectal' 'Rubio_2015_Rectal' 'Ceko_Woo_MPA1_Mech' 'Ceko_MPA2_Mech' ...
            'DeYoung_2009_WM' 'vanAst_2016_WM' 'Aron_2007_RespSel' 'Xue_2008_RespSel' 'ds101_SimonConflict_NYU' 'Kelly_2008_Flanker' 'Gianaros_2014_IAPS' ...
            'Yarkoni_2011_IAPS' 'Kross_2011_Rejection' 'Krishnan_2016_VicariousPain' 'Losin_Geuter_2018_BMRK5_IADS' 'Kragel_PM01_IADS'};
        
        for i = 1:18
            
            Domain(sorted_study_labels == i) = domains(i);
            Subdomain(sorted_study_labels == i) = subdomains(i);
            imagenames(sorted_study_labels == i) = networknames(i);
            
            StudyCodes(sorted_study_labels == i) = studycodes(i);
        end
        
        data_obj.metadata_table = table(Domain, Subdomain, imagenames, Studynumber, Orig_Studynumber, StudyCodes);
        data_obj.additional_info = networknames;
        
        disp('Downloaded and created object successfully.')
        disp('To save for future use (no re-download), store the object in a')
        disp('variable called data_obj, and save this variable in a file called')
        disp('kragel_2018_nat_neurosci_270_subjects_test_images.mat on your Matlab path.');
        
        % save kragel_2018_nat_neurosci_270_subjects_test_images data_obj
        
        image_obj = data_obj;
        
    catch
        % retrieve_neurovault_collection did not work. Download from
        % Dropbox:
        
        myfile = 'kragel_2018_nat_neurosci_270_subjects_test_images.mat';
        
        disp('Retrieving from Neurovault failed. Trying to download from Google Drive.')
        disp('Saving file with objects: kragel_2018_nat_neurosci_270_subjects_test_images.mat')
        
        %websave(myfile, 'https://www.dropbox.com/s/i88qgg88lgsm0s6/kragel_2018_nat_neurosci_270_subjects_test_images.mat?dl=1');
        
        try
        websave(myfile, 'https://drive.google.com/open?id=1ghDaM55w3dHW2StZ74VTQnJXoE_2uQKm&authuser=tor.d.wager%40dartmouth.edu&usp=drive_fs');
        
        catch
            % figshare
            websave(myfile, 'https://figshare.com/ndownloader/files/42143352')
        end

        fprintf('Loading %s\n', myfile);
        load(myfile)
        
        image_obj = data_obj;
        networknames = data_obj.additional_info;
        imagenames = data_obj.metadata_table.imagenames;
        
    end % try Neurovault...catch
    
end

end % load kragel18_alldata


% ------------------------------------------------------------------------
% Categorized listing of everything load_image_set can load
% ------------------------------------------------------------------------

function S = list_image_sets(mode)
% Build a struct of categorized tables of loadable keywords. With mode 'print'
% (default) each table is printed to the screen under a descriptive title. The
% struct is also returned so callers can query it (e.g. tmp = load_image_set('list')).
%
% Categories: signatures, datasets (person-level), networks (network/ICA/topic),
% surface (CIFTI grayordinate), gradients (gradient/basis), metaanalysis.

if nargin < 1, mode = 'print'; end

S = struct();

% 1) Multivariate signatures (keeps the historical domain-flag table).
S.signatures = list_signatures;

% 2) Person-level / subject-level sample datasets (many images per person).
S.datasets = local_imageset_table({ ...
    'emotionreg',            'Wager 2008 emotion-regulation sample (reappraise-vs-look contrasts, ~30 subjects)', 'fmri_data'; ...
    'bmrk3 (or pain)',       'BMRK3 thermal-pain dataset (subjects x temperatures, with ratings)',                'fmri_data'; ...
    'kragel270',             'Kragel 2018 270-subject multi-study dataset (pain/cognition/emotion)',              'fmri_data'; ...
    'dpsp_hotwarm',          'Dartmouth DPSP hot-vs-warm pain contrasts',                                         'fmri_data'; ...
    'dpsp_rejectorfriend',   'Dartmouth DPSP rejecter-vs-friend contrasts',                                       'fmri_data'; ...
    'guilt',                 'Guilt-behavior contrast images',                                                    'fmri_data'; ...
    'stroop',                'Stroop cognitive-control task images',                                              'fmri_data'});

% 3) Network / ICA / topic maps (a map per network, component, or topic).
S.networks = local_imageset_table({ ...
    'bucknerlab',                    'Yeo/Buckner 7 resting-state cortical networks',                     'fmri_data'; ...
    'bucknerlab_wholebrain',         'Yeo/Buckner 7 networks incl. subcortex',                            'fmri_data'; ...
    'bucknerlab_wholebrain_plus',    'Yeo/Buckner 7 networks + extra subcortical structures',             'fmri_data'; ...
    'bgloops (or pauli)',            'Pauli 2016 basal-ganglia cortico-striatal loop networks',           'fmri_data'; ...
    'neurosynth',                    'Yarkoni 2013 Neurosynth feature set 1',                             'fmri_data'; ...
    'neurosynth_topics_fi',          'Neurosynth 100 topic maps, forward inference (p(activation|topic))','fmri_data'; ...
    'neurosynth_topics_ri',          'Neurosynth 100 topic maps, reverse inference (p(topic|activation))','fmri_data'; ...
    'hcp_ica15 / hcp_ica25 / hcp_ica50', 'HCP resting-state group-ICA components (surface; see below)',  'fmri_surface_data'; ...
    'allengenetics',                 'Allen Human Brain Atlas gene-expression components',                'fmri_data'});

% 4) Surface / grayordinate (CIFTI) map sets -> fmri_surface_data.
S.surface = local_imageset_table({ ...
    'hcp_ica15 (or hcp15)',  'HCP group-ICA, 15 components (fs_LR-32k + subcortex, 91k grayordinates)',  'fmri_surface_data'; ...
    'hcp_ica25 (or hcp25)',  'HCP group-ICA, 25 components (91k grayordinates)',                         'fmri_surface_data'; ...
    'hcp_ica50 (or hcp50)',  'HCP group-ICA, 50 components (91k grayordinates)',                         'fmri_surface_data'; ...
    'spectral_bases',        '200 spectral (Laplacian eigenmap) basis functions (91k grayordinates)',    'fmri_surface_data'});

% 5) Gradients and spatial-basis maps.
S.gradients = local_imageset_table({ ...
    'transcriptomic_gradients',        'Allen gene-expression principal gradients PC1-PC3 (volumetric)',   'fmri_data'; ...
    'marg (or principalgradient)',     'Margulies 2016 principal functional connectivity gradient',        'fmri_data'; ...
    'margfsl',                         'Margulies principal gradient in MNI152NLin6Asym (FSL) space',       'fmri_data'; ...
    'spectral_bases',                  '200 spectral basis functions (surface; also under Surface)',        'fmri_surface_data'; ...
    'mito_maps (or mito)',             'Mitochondrial energetic-capacity maps: CI, CII, CIV, MitoD, MRC, TRC', 'fmri_data'; ...
    'pet_2027 (or pet_expanded)',      '2027 expanded PET/SPECT tracer set: 52 maps, 29 molecular targets',  'fmri_data'; ...
    'cytokine_mrna (or cytokines)',    '2027 Allen cytokine and chemokine receptor gene expression (72 genes)', 'fmri_data'});

% 6) Meta-analysis, receptor, and curated-domain map sets.
S.metaanalysis = local_imageset_table({ ...
    'emometa',               'Wager/Kang 2015 discrete-emotion meta-analysis (anger, disgust, fear, happy, sad)', 'fmri_data'; ...
    'pet (or hansen22)',     'Hansen 2022 PET neurotransmitter-receptor density maps',                            'fmri_data'; ...
    'kragelemotion',         'Kragel 2016 emotion-category classification patterns (7 emotions)',                 'fmri_data'; ...
    'kragelschemas',         'Kragel 2019 emotion-schema patterns (22 emotions)',                                 'fmri_data'; ...
    'multiaversive (or mpa2)','Ceko 2022 multimodal aversive patterns (general + 4 modalities)',                  'fmri_data'; ...
    'enigma',                '2027 ENIGMA structural case-control effect sizes, Desikan-Killiany (31 maps)',     'fmri_data'; ...
    'enigma_all',            '2027 ENIGMA structural effect sizes, all contrasts (185 maps)',                     'fmri_data'});

if strcmp(lower(char(mode)), 'print')
    local_print_titled(S.signatures,   'MULTIVARIATE SIGNATURES (apply with apply_mask / dot-product; domain flags shown)');
    local_print_titled(S.datasets,     'PERSON-LEVEL DATASETS (subject-level images; ready for ttest / predict)');
    local_print_titled(S.networks,     'NETWORK, ICA & TOPIC MAPS (for similarity / dual-regression against your data)');
    local_print_titled(S.surface,      'SURFACE / GRAYORDINATE (CIFTI) MAP SETS -> fmri_surface_data');
    local_print_titled(S.gradients,    'GRADIENTS & SPATIAL-BASIS MAPS');
    local_print_titled(S.metaanalysis, 'META-ANALYSIS, RECEPTOR & CURATED-DOMAIN MAP SETS');
    fprintf('\nLoad any of the above with: obj = load_image_set(''<keyword>'');\n');
    fprintf('Signatures are also queryable in the struct returned by load_image_set(''list'').\n\n');
end

end % list_image_sets


function t = local_imageset_table(rows)
% rows: N x 3 cell {keyword, description, returns} -> a 3-column table.
t = cell2table(rows, 'VariableNames', {'keyword', 'description', 'returns'});
end


function local_print_titled(t, titlestr)
% Print a descriptive title and then the table.
fprintf('\n==== %s ====\n', titlestr);
disp(t);
end


function table_list = list_signatures



pain =      [1 1 1 1 0 0 0 0 0 0   1 1 0 0 0   0 0 0 0 0 0 0   1 0 0 0   1 0   1 1 1 0 0    0 0 0 0 0 0 0 0 1 0 0]';
negemo =    [0 0 0 0 1 1 0 0 0 0   0 0 0 1 1   0 1 0 1 0 1 0   0 0 1 1   0 0   1 0 0 1 1    0 0 0 0 0 0 1 0 0 1 1]';
empathy =   [0 0 0 0 0 0 1 1 0 0   0 0 1 1 0   0 0 0 0 0 0 0   0 0 0 0   0 1   0 0 0 0 0    0 0 0 0 0 0 0 0 0 0 0]';
physio =    [0 0 0 0 0 0 0 0 1 1   0 0 0 0 0   0 0 0 0 0 0 0   0 0 0 0   0 0   0 0 0 0 0    0 0 0 0 0 0 0 0 0 0 0]';
posemo =    [0 0 0 0 0 0 0 0 0 0   0 0 0 0 0   1 0 1 0 0 0 0   0 0 0 0   0 0   0 0 0 0 0    0 0 0 0 0 0 0 1 0 0 0]';
cogcontrol =[0 0 0 0 0 0 0 0 0 0   0 0 0 0 0   0 0 0 0 0 0 0   0 1 0 0   0 0   0 0 0 0 0    0 0 1 0 0 0 0 0 0 0 0]';
regulation =[0 0 0 0 0 0 0 0 0 0   0 0 0 0 0   0 0 0 0 0 0 0   0 0 0 0   0 0   0 0 0 0 0    1 1 0 0 0 0 0 0 0 0 0]';
reward =    [0 0 0 0 0 0 0 0 0 0   0 0 0 0 0   0 0 0 0 0 0 0   0 0 0 0   0 0   0 0 0 0 0    0 0 0 1 1 1 0 1 0 0 0]';
other =     [0 0 0 0 0 0 0 0 0 0   0 0 0 0 0   0 0 0 0 1 0 1   0 0 0 0   0 0   0 0 0 0 0    0 0 0 1 1 1 0 0 0 0 0]';

keyword = {'NPS' 'NPSpos' 'NPSneg' 'SIIPS' 'PINES' 'Rejection' 'VPS' 'VPS_nooccip' 'GSR' 'Heart' ...
    'FM-Multisens' 'FM-pain' 'Empathic_Care' 'Empathic_Dist' 'Guilt_behavior' ...
    'Amused' 'Angry' 'Content' 'Fearful' 'Neutral' 'Sad' 'Surprised' ...
    'Kragel18Pain' 'Kragel18CogControl' 'Kragel18NegEmotion' 'Reddan18CSplus_vs_CSminus' ...
    'GeuterPaincPDM' 'ZhouVPS' ...
    'General aversive' 'Mech pain' 'Thermal pain' 'Aversive Sound' 'Aversive Visual'  ...
    'PlaceboPvsC_Antic' 'PlaceboPvsC_Pain' 'stroop' 'NCS' 'NCSdrugs' 'NCSfood' 'Painvalue' 'Moneyvalue' 'Shockintensity' 'VIFS' 'PiFoneM'}';

imagenames = {'weights_NSF_grouppred_cvpcr.img' ...     % Wager et al. 2013 NPS   - somatic pain
    'NPSp_Lopez-Sola_2017_PAIN.img' ...                 % 2017 Lopez-Sola positive NPS regions only
    'NPSn_Lopez-Sola_2017_PAIN.img' ...                 % 2017 Lopez-Sola negative NPS regions only, excluding visual
    'nonnoc_v11_4_137subjmap_weighted_mean.nii' ...     % Woo 2017 SIIPS - stim-indep pain
    'Rating_Weights_LOSO_2.nii'  ...                    % Chang 2015 PINES - neg emo
    'dpsp_rejection_vs_others_weights_final.nii' ...    % Woo 2014 romantic rejection
    'bmrk4_VPS_unthresholded.nii' ...                   % Krishnan 2016 Vicarious pain VPS
    'Krishnan_2016_VPS_bmrk4_Without_Occipital_Lobe.nii' ... % Krishnan 2016 no occipital
    'ANS_Eisenbarth_JN_2016_GSR_pattern.img' ...        % Eisenbarth 2016 autonomic - GSR
    'ANS_Eisenbarth_JN_2016_HR_pattern.img' ...         % Eisenbarth 2016 autonomic - heart rate (HR)
    'FM_Multisensory_wholebrain.nii' ...                % 2017 Lopez-Sola fibromyalgia
    'FM_pain_wholebrain.nii' ...                        % 2017 Lopez-Sola fibromyalgia
    'Ashar_2017_empathic_care_marker.nii' ...           % 2017 Ashar et al. Empathic care and distress
    'Ashar_2017_empathic_distress_marker.nii' ...       
    'Yu_guilt_SVM_sxpo_sxpx_EmotionForwardmask.nii' ...     % Yu 2019 Cer Ctx Guilt behavior
    'mean_3comp_amused_group_emotion_PLS_beta_BSz_10000it.img' ...  % Kragel 2015 emotion PLS maps
    'mean_3comp_angry_group_emotion_PLS_beta_BSz_10000it.img' ...
    'mean_3comp_content_group_emotion_PLS_beta_BSz_10000it.img' ...
    'mean_3comp_fearful_group_emotion_PLS_beta_BSz_10000it.img' ...
    'mean_3comp_neutral_group_emotion_PLS_beta_BSz_10000it.img' ...
    'mean_3comp_sad_group_emotion_PLS_beta_BSz_10000it.img' ...
    'mean_3comp_surprised_group_emotion_PLS_beta_BSz_10000it.img' ...
    'bPLS_Wholebrain_Pain.nii'  ...                         % Kragel 2018 whole-brain pain cog control neg emotion
    'bPLS_Wholebrain_Cognitive_Control.nii'  ...
    'bPLS_Wholebrain_Negative_Emotion.nii'  ...
    'IE_ImEx_Acq_Threat_SVM_nothresh.nii.gz' ...
    'Geuter_2020_cPDM_combined_pain_map.nii' ...
    'General_vicarious_pain_pattern_unthresholded.nii' ...  % Zhou 2020 eLife vicarious pain
    'General_bplsF_unthr.nii'  ...                          % MPA2 general vs. specific aversiveness
    'Mechanical_bplsF_unthr.nii'  ...
    'Thermal_bplsF_unthr.nii'  ...
    'Sound_bplsF_unthr.nii'  ...
    'Visual_bplsF_unthr.nii'  ...
    'PlaceboPredict_Anticipation.img'   ...                 % Wager 2011 prediction of placebo brain [P - C]->behav [P - C]
    'PlaceboPredict_PainPeriod.img'    ...                  % During pain [P - C]->behav [P - C]
    'stroop_pattern_wani_121416.nii' ...
    'craving_wmapN99_boot10K_02-May-2022.img' ...           % Kober 2022 Craving NCS signature
    'wmap_onlyDRUGS_l2nGM_N99_20220428.img' ...
    'wmap_onlyFOOD_l2nGM_N99_20220428.img' ...
    'painvalue_weights_fdr05.nii.gz' ...                    % Coll 2022 PNAS decision value pain
    'moneyvalue_weights_fdr05.nii.gz' ...
    'shockintensity_weights_fdr05.nii.gz' ...
    'VIFS.nii' ...                                          % visually induced fear
    'PiFoneM_unthresholded'                                 % picture induced fear of neck movement
    }';

table_list = table(keyword, pain, negemo, posemo, empathy, physio, cogcontrol, regulation, reward, other, imagenames);

end % table_list


% =========================================================================
% DPSP loaders (Woo et al. 2014; single-subject condition maps in
% CanlabCore/Sample_datasets/DPSP_pain_rejection_participant_maps)
% =========================================================================

function [image_obj, networknames, imagenames] = load_DPSP_hotwarm
    % Hot vs Warm binary-classification setup. Returns hw_obj ready for
    % xval_SVM / fmri_data.predict:
    %   - .dat columns are images (n_subjects x 2 in order [hot; warm])
    %   - .Y is effects-coded +1 for hot, -1 for warm
    %   - .metadata_table.subj_id provides the subject grouping
    %     (extract with grp2idx for xval_SVM's id argument)

    [image_obj, networknames, imagenames] = load_dpsp_pair('hot', 'warm');
end


function [image_obj, networknames, imagenames] = load_DPSP_rejectorfriend
    % Rejector vs Friend binary-classification setup. Same shape as
    % load_DPSP_hotwarm: rejector -> +1, friend -> -1.

    [image_obj, networknames, imagenames] = load_dpsp_pair('rejector', 'friend');
end


function [image_obj, networknames, imagenames] = load_dpsp_pair(cond_pos, cond_neg)
    % Shared loader for any pair of DPSP single-subject condition maps.
    %   cond_pos -> +1 class, cond_neg -> -1 class.

    canlabcore_dir = fileparts(fileparts(which('fmri_data')));
    sample_dir = fullfile(canlabcore_dir, 'Sample_datasets', ...
                          'DPSP_pain_rejection_participant_maps');

    pos_path = fullfile(sample_dir, sprintf('DPSP_single_subject_images_%s.mat', cond_pos));
    neg_path = fullfile(sample_dir, sprintf('DPSP_single_subject_images_%s.mat', cond_neg));
    if ~exist(pos_path, 'file') || ~exist(neg_path, 'file')
        error('load_image_set:DPSP:Missing', ...
            'Could not find DPSP files in %s.', sample_dir);
    end

    pos_var = sprintf('single_subject_images_%s', cond_pos);
    neg_var = sprintf('single_subject_images_%s', cond_neg);

    P = load(pos_path, pos_var);   pos_obj = P.(pos_var);
    N = load(neg_path, neg_var);   neg_obj = N.(neg_var);

    % Apply gray-matter mask if available (matches the walkthrough
    % preprocessing).
    gm_file = which('gray_matter_mask.nii');
    if ~isempty(gm_file)
        gm = fmri_data(gm_file, [], 'noverbose');
        pos_obj = apply_mask(pos_obj, gm);
        neg_obj = apply_mask(neg_obj, gm);
    end

    % Concatenate; remove voxels reintroduced as all-zero by cat().
    image_obj = cat(pos_obj, neg_obj);
    image_obj = remove_empty(image_obj);

    n = size(pos_obj.dat, 2);
    image_obj.Y = [ones(n, 1); -ones(n, 1)];

    % Subject id: stack the metadata_table subj_id columns so id is
    % aligned with image_obj.dat columns.
    if isprop(pos_obj, 'metadata_table') && istable(pos_obj.metadata_table) ...
            && any(strcmpi(pos_obj.metadata_table.Properties.VariableNames, 'subj_id'))
        image_obj.metadata_table = vertcat( ...
            pos_obj.metadata_table(:, {'subj_id'}), ...
            neg_obj.metadata_table(:, {'subj_id'}));
        image_obj.metadata_table.condition = [ ...
            repmat({cond_pos}, n, 1); repmat({cond_neg}, n, 1)];
    end

    image_obj.Y_names = {sprintf('%s_vs_%s', cond_pos, cond_neg)};

    networknames = format_strings_for_legend(image_obj.image_names);
    if length(networknames) == 1
        networknames = repmat(networknames, size(image_obj.dat, 2), 1);
    end

    % Normalise imagenames to a cell array of char so the verbose
    % printout in the parent (fprintf('%s\n', imagenames{:})) works.
    fp = image_obj.fullpath;
    if isempty(fp)
        imagenames = {pos_path; neg_path};
    elseif ischar(fp)
        imagenames = cellstr(fp);
    elseif isstring(fp)
        imagenames = cellstr(fp);
    elseif iscell(fp)
        imagenames = fp(:);
    else
        imagenames = {pos_path; neg_path};   % conservative fallback
    end
end

