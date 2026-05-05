% Author: Fleming Peck

% Format data and compute surrogate comodulograms for all participants.
% Outputs: ASD_MIraw, ASD_MIsurr, ASD_MInorm, ASD_order
%          TD_MIraw,  TD_MIsurr,  TD_MInorm,  TD_order
% Also saves per-participant .mat files to save_dir.

outcomes = readtable('/Users/flemingpeck/Dropbox (BCH)/BCH/Levin Lab/ABCCT/PAC/ABCCT_outcomes.csv');

% t1
% src_dir = '/Volumes/LaCie/Levin/PAC/PAC analysis variables';
% save_dir = '/Volumes/LaCie/Levin/PAC/PAC analysis variables';

% t2
src_dir = '/Volumes/LaCie/Levin/PAC/ABCCT T2/pac_t2';
save_dir = '/Volumes/LaCie/Levin/PAC/ABCCT T2/t2 PAC variables';

cd(src_dir);
flist = dir('*.mat');
flist = {flist.name}';

%%
% test to see if channels all in the same order (they are)

FileName = flist;
Chans = NaN(length(flist),18);
chan_order = table(FileName, Chans);

for f = 1:size(flist,1)

    disp(f);
    disp(flist{f});

    file = load(flist{f});
    chan_order{f,2} = file.file_proc_info.beapp_indx{1,1};

end

%%

% open all files and create huge blocks for ASD and no ASD conditions
% make sure to keep track of participant indexes

% MIraw block -- "rawmi_comod"
% MIsurr block -- need to generate this
% for each channel

% initialize counts for the order
ASD_count = 0;
TD_count = 0;
TD_order = {};
ASD_order = {};
n_bins = 18;

for f = 1:size(flist,1)

    disp(f);
    disp(flist{f});
    cd(src_dir);

    % load file
    load(flist{f});

    % don't count if nan (participant had fewer than 6 segments)
    if isnan(rawmi_comod{1,1}(1,1,1))
        disp('PAC not processed');
        continue;
    end

    surr_comod = nan(size(amp_dist{1},1),size(amp_dist{1},2),size(amp_dist{1},3));

    amp_dist = amp_dist{:,:,:,:,:};

    % calculate surrogate comodulogram
    for chan = 1:size(amp_dist,4)
        if ~isnan(amp_dist(1,1,1,chan,1))
            for hf = 1:size(amp_dist,1)
                for lf = 1:size(amp_dist,2)

                    % 9.10.20
                    surrs = nan(200,1);

                    % surrogates start at 2
                    for surr = 2:size(amp_dist,5)
                        amp_dist(hf,lf,:,chan,surr) = amp_dist(hf,lf,:,chan,surr) ./ sum(amp_dist(hf,lf,:,chan,surr));
                        amplitude_dist = amp_dist(hf,lf,:,chan,surr);
                        amplitude_dist = squeeze(amplitude_dist)';
                        divergence_kl = sum(amplitude_dist .* log(amplitude_dist * n_bins));
                        surrs(surr - 1) = divergence_kl / log(n_bins);
                    end

                    surr_comod(hf, lf, chan) = nanmean(surrs);
                end
            end
        end
    end

    % identify diagnosis
    id = flist{f};
    id = id(1:8);
    [~,index] = ismember(id,outcomes.Participant);
    dx = outcomes.ASD(index);
    outcomes.ComputedSurr(index) = 1;

    if dx == 1

        ASD_count = ASD_count + 1;
        ASD_MIsurr(:,:,:,ASD_count) = surr_comod;
        ASD_MIraw(:,:,:,ASD_count) = rawmi_comod{:,:,:};
        ASD_MInorm(:,:,:,ASD_count) = zscore_comod{:,:,:};
        ASD_order{ASD_count} = id;

    elseif dx == 0

        TD_count = TD_count + 1;
        TD_MIsurr(:,:,:,TD_count) = surr_comod;
        TD_MIraw(:,:,:,TD_count) = rawmi_comod{:,:,:};
        TD_MInorm(:,:,:,TD_count) = zscore_comod{:,:,:};
        TD_order{TD_count} = id;

    else
        disp('NO DIAGNOSIS????')
    end

    cd(save_dir);
    save(strcat(id,'_pac_results','.mat'),'comodulogram',...
        'comodulogram_column_headers','comodulogram_row_headers',...
        'comodulogram_third_dim_headers','amp_dist','zscore_comod',...
        'rawmi_comod','phase_bias_comod','file_proc_info','surr_comod');

    clearvars -except flist TD_MIsurr TD_MIraw TD_MInorm TD_order n_bins ...
        TD_count ASD_MIsurr ASD_MIraw ASD_MInorm ASD_order ASD_count src_dir save_dir outcomes

end

cd(save_dir);
writetable(outcomes,'PAC_log_t2.xlsx');
