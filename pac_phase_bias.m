% Author: Fleming Peck

% Phase bias analysis. Covers:
%   1. Load amplitude distributions per group
%   2. Find max phase bin per freq pair
%   3. Compute circular mean phase per participant -> group average
%   4. Plot phase maps (circular colormap)
%   5. Polar plots of phase bin proportions (posterior/anterior/FP1FP2/T3T4)
%   6. Per-participant bin proportions at specific phase angles -> outcomes table
%   7. calc_phase_bins helper analysis

% Assumes ASD_sig_clusters, TD_sig_clusters, ASD_MIsurr are in workspace
% (from pac_within_group_clusters.m)

outcomes = readtable('/Users/flemingpeck/Dropbox (BCH)/BCH/Levin Lab/ABCCT/PAC/ABCCT_outcomes.csv');

chan_labels = ["FP2","Fz","FP1","F3","F7","C3","T3","P3","T5","Pz","O1","O2","P4","T6","C4","T4","F8","F4"];

alpha = linspace((-17/18) * pi, (17/18) * pi, 18);

% cluster masks (used throughout)
overlap_clusters  = ASD_sig_clusters .* TD_sig_clusters;
ASDonly_clusters  = ASD_sig_clusters - TD_sig_clusters;
ASDonly_clusters(ASDonly_clusters == -1) = 0;
% zeroing out the scattered ASD-only overlap at high low frequencies
% FP1
ASDonly_clusters(15:18,7:10,1) = 0;
% FP2
ASDonly_clusters(15:21,5:10,3) = 0;

%% load amplitude distributions per group

% cd to wherever the results files live
flist = dir('*results.mat');
flist = {flist.name}';

ASD_count = 0;
TD_count  = 0;
TD_order_dist  = {};
ASD_order_dist = {};

for f = 1:size(flist,1)

    disp(f);
    load(flist{f});

    % don't count if nan (participant had fewer than 6 segments)
    if isnan(zscore_comod{1,1,1})
        disp('PAC not processed');
        continue;
    end

    id = flist{f};
    id = id(1:8);
    [~,index] = ismember(id,outcomes.Participant);
    dx = outcomes.ASD(index);

    if dx == 1
        ASD_count = ASD_count + 1;
        ASD_amp_dist(:,:,:,:,ASD_count) = squeeze(amp_dist(:,:,:,:,1));
        ASD_order_dist{ASD_count} = id;
    elseif dx == 0
        TD_count = TD_count + 1;
        TD_amp_dist(:,:,:,:,TD_count) = squeeze(amp_dist(:,:,:,:,1));
        TD_order_dist{TD_count} = id;
    end

    clearvars amp_dist

end

%% find max phase bin for each freq pair

ASD_max_phase_bin   = nan(size(ASD_MIsurr,1),size(ASD_MIsurr,2),size(ASD_MIsurr,3));
ASD_max_phase_value = nan(size(ASD_MIsurr,1),size(ASD_MIsurr,2),size(ASD_MIsurr,3));
TD_max_phase_bin    = nan(size(ASD_MIsurr,1),size(ASD_MIsurr,2),size(ASD_MIsurr,3));
TD_max_phase_value  = nan(size(ASD_MIsurr,1),size(ASD_MIsurr,2),size(ASD_MIsurr,3));

for hf = 1:size(ASD_MIsurr,1)
    for lf = 1:size(ASD_MIsurr,2)
        for ch = 1:size(ASD_MIsurr,3)

            % bins x participants
            bins = squeeze(ASD_amp_dist(hf,lf,:,ch,:));
            [m, idx] = max(mean(bins,2));
            ASD_max_phase_bin(hf,lf,ch)   = idx;
            ASD_max_phase_value(hf,lf,ch) = m;

            bins = squeeze(TD_amp_dist(hf,lf,:,ch,:));
            [m, idx] = max(mean(bins,2));
            TD_max_phase_bin(hf,lf,ch)   = idx;
            TD_max_phase_value(hf,lf,ch) = m;

        end
    end
end

%% plot max phase bin maps

ASD_phase_in_clusters = ASD_max_phase_bin .* ASD_sig_clusters;
TD_phase_in_clusters  = TD_max_phase_bin  .* TD_sig_clusters;

cd('/Volumes/Flem/ABBCT T1/Phase bias maps')

f = load('/Volumes/Flem/ABBCT T1/pac_8.20.20/A04H6847_20170811_pac_results.mat');

for ch = 1:18

    im = ASD_phase_in_clusters(:,:,ch);
    fig = figure;
    all = heatmap(flipud(im),'Colormap',pink,'XData',f.comodulogram_column_headers,'YData',flipud(f.comodulogram_row_headers), ...
        'XLabel','Phase Frequency (Hz)','YLabel','Amplitude Frequency (Hz)','Title',chan_labels(ch),...
        'ColorLimits',[0 18]);
    saveas(all,strcat(chan_labels(ch),'_ASD_phase_in_clusters','.png'));

    im = TD_phase_in_clusters(:,:,ch);
    fig = figure;
    all = heatmap(flipud(im),'Colormap',pink,'XData',f.comodulogram_column_headers,'YData',flipud(f.comodulogram_row_headers), ...
        'XLabel','Phase Frequency (Hz)','YLabel','Amplitude Frequency (Hz)','Title',chan_labels(ch),...
        'ColorLimits',[0 18]);
    saveas(all,strcat(chan_labels(ch),'_TD_phase_in_clusters','.png'));

end

%% compute circular mean phase per participant

ASD_phase_matrix = zeros(21,10,18,211);

for p = 1:211
    disp(p)
    for hf = 1:21
        for lf = 1:10
            for ch = 1:18
                ASD_phase_matrix(hf, lf, ch, p) = circ_mean(alpha',squeeze(ASD_amp_dist(hf,lf,:,ch,p)));
            end
        end
    end
end

TD_phase_matrix = zeros(21,10,18,104);

for p = 1:104
    disp(p)
    for hf = 1:21
        for lf = 1:10
            for ch = 1:18
                TD_phase_matrix(hf, lf, ch, p) = circ_mean(alpha',squeeze(TD_amp_dist(hf,lf,:,ch,p)));
            end
        end
    end
end

%% group average circular mean

ASD_phase_bias_avg = zeros(21,10,18);
TD_phase_bias_avg  = zeros(21,10,18);

for hf = 1:21
    for lf = 1:10
        for ch = 1:18
            ASD_phase_bias_avg(hf, lf, ch) = circ_mean(squeeze(ASD_phase_matrix(hf,lf,ch,:)));
            TD_phase_bias_avg(hf, lf, ch)  = circ_mean(squeeze(TD_phase_matrix(hf,lf,ch,:)));
        end
    end
end

ASD_clusters_phase = ASD_phase_bias_avg;
TD_clusters_phase  = TD_phase_bias_avg;

%% plot phase maps (circular colormap)

for ch = 1:18

    im = ASD_clusters_phase(:,:,ch);
    fig = figure;
    imagesc(flipud(im));
    set(gca, 'YTick',1:21,'YTickLabel', flipud(comodulogram_row_headers));
    set(gca, 'XTick',1:18,'XTickLabel', comodulogram_column_headers);
    phasemap;
    xlabel('Phase Frequency (Hz)');
    ylabel('Amplitude Frequency (Hz)');
    title(chan_labels(ch));
    saveas(fig,strcat('/Volumes/Flem/ABBCT T1/Images/cluster phase maps allfreqpairs v2/ASD_',chan_labels(ch),'_cluster_phase_allfreqpairs','.png'));

    im = TD_clusters_phase(:,:,ch);
    fig = figure;
    imagesc(flipud(im));
    set(gca, 'YTick',1:21,'YTickLabel', flipud(comodulogram_row_headers));
    set(gca, 'XTick',1:18,'XTickLabel', comodulogram_column_headers);
    phasemap;
    xlabel('Phase Frequency (Hz)');
    ylabel('Amplitude Frequency (Hz)');
    title(chan_labels(ch));
    saveas(fig,strcat('/Volumes/Flem/ABBCT T1/Images/cluster phase maps allfreqpairs v2/TD_',chan_labels(ch),'_cluster_phase_allfreqpairs','.png'));

end

%% polar plots: group-average phase bin proportions

% For each cluster region, find the max phase bin across all significant
% freq pairs for each participant and plot the distribution of max bins.

%%%%% posterior channels [8,13,9,14,10,11,12] -- overlap clusters %%%%%

x    = overlap_clusters(:,:,[8,13,9,14,10,11,12]);
idxs = find(x ~= 0);
[y1, y2, y3] = ind2sub([21 10 7],idxs);

% ASD
curr  = ASD_amp_dist(:,:,:,[8,13,9,14,10,11,12],:);
count = 0;
proportions = zeros(size(alpha));
for p = 1:size(curr,5)
    if isnan(curr(1,1,1,1,p)); continue; end
    count = count + 1;
    for i = 1:size(y1,1)
        bins = squeeze(curr(y1(i),y2(i),:,y3(i),p));
        [~, idx] = max(mean(bins,2));
        proportions(idx) = proportions(idx) + 1;
    end
end
pb_posterior_ASD_proportions = proportions / (count * length(y1));

% TD
curr  = TD_amp_dist(:,:,:,[8,13,9,14,10,11,12],:);
count = 0;
proportions = zeros(size(alpha));
for p = 1:size(curr,5)
    if isnan(curr(1,1,1,1,p)); continue; end
    count = count + 1;
    for i = 1:size(y1,1)
        bins = squeeze(curr(y1(i),y2(i),:,y3(i),p));
        [~, idx] = max(mean(bins,2));
        proportions(idx) = proportions(idx) + 1;
    end
end
pb_posterior_TD_proportions = proportions / (count * length(y1));

figure;
f = polarplot([alpha, alpha(1)], [pb_posterior_ASD_proportions, pb_posterior_ASD_proportions(1)],'-s','LineWidth',2,'Color',[0.8500 0.3250 0.0980]);
hold on
polarplot([alpha, alpha(1)], [pb_posterior_TD_proportions, pb_posterior_TD_proportions(1)],'-s','LineWidth',2,'Color',[0.4660 0.6740 0.1880]);
title('Posterior phase bias');
rlim([0 .12]);
legend({'ASD','TD'})
saveas(f,'/Volumes/Flem/ABBCT T1/Images/Phase bias max bin in clusters/posterior.pdf');


%%%%%%% anterior channels [1,2,3,4,5,17,18] -- overlap clusters %%%%%

x    = overlap_clusters(:,:,[1,2,3,4,5,17,18]);
idxs = find(x ~= 0);
[y1, y2, y3] = ind2sub([21 10 7],idxs);

% ASD
curr  = ASD_amp_dist(:,:,:,[1,2,3,4,5,17,18],:);
count = 0;
proportions = zeros(size(alpha));
for p = 1:size(curr,5)
    if isnan(curr(1,1,1,1,p)); continue; end
    count = count + 1;
    for i = 1:size(y1,1)
        bins = squeeze(curr(y1(i),y2(i),:,y3(i),p));
        [~, idx] = max(mean(bins,2));
        proportions(idx) = proportions(idx) + 1;
    end
end
pb_anterior_ASD_proportions = proportions / (count * length(y1));

% TD
curr  = TD_amp_dist(:,:,:,[1,2,3,4,5,17,18],:);
count = 0;
proportions = zeros(size(alpha));
for p = 1:size(curr,5)
    if isnan(curr(1,1,1,1,p)); continue; end
    count = count + 1;
    for i = 1:size(y1,1)
        bins = squeeze(curr(y1(i),y2(i),:,y3(i),p));
        [~, idx] = max(mean(bins,2));
        proportions(idx) = proportions(idx) + 1;
    end
end
pb_anterior_TD_proportions = proportions / (count * length(y1));

figure;
f = polarplot([alpha, alpha(1)], [pb_anterior_ASD_proportions, pb_anterior_ASD_proportions(1)],'-s','LineWidth',2,'Color',[0.8500 0.3250 0.0980]);
hold on
polarplot([alpha, alpha(1)], [pb_anterior_TD_proportions, pb_anterior_TD_proportions(1)],'-s','LineWidth',2,'Color',[0.4660 0.6740 0.1880]);
rlim([0 .12]);
title('Anterior phase bias');
legend({'ASD','TD'})
saveas(f,'/Volumes/Flem/ABBCT T1/Images/Phase bias max bin in clusters/anterior.pdf');


%%%%% FP1/FP2 [1,3] -- overlap clusters %%%%%

x    = overlap_clusters(:,:,[1,3]);
idxs = find(x ~= 0);
[y1, y2, y3] = ind2sub([21 10 2],idxs);

% ASD
curr  = ASD_amp_dist(:,:,:,[1,3],:);
count = 0;
proportions = zeros(size(alpha));
for p = 1:size(curr,5)
    if isnan(curr(1,1,1,1,p)); continue; end
    count = count + 1;
    for i = 1:size(y1,1)
        bins = squeeze(curr(y1(i),y2(i),:,y3(i),p));
        [~, idx] = max(mean(bins,2));
        proportions(idx) = proportions(idx) + 1;
    end
end
pb_fp1fp2_ASD_proportions = proportions / (count * length(y1));

% TD
curr  = TD_amp_dist(:,:,:,[1,3],:);
count = 0;
proportions = zeros(size(alpha));
for p = 1:size(curr,5)
    if isnan(curr(1,1,1,1,p)); continue; end
    count = count + 1;
    for i = 1:size(y1,1)
        bins = squeeze(curr(y1(i),y2(i),:,y3(i),p));
        [~, idx] = max(mean(bins,2));
        proportions(idx) = proportions(idx) + 1;
    end
end
pb_fp1fp2_TD_proportions = proportions / (count * length(y1));

figure;
f = polarplot([alpha, alpha(1)], [pb_fp1fp2_ASD_proportions, pb_fp1fp2_ASD_proportions(1)],'-s','LineWidth',2,'Color',[0.8500 0.3250 0.0980]);
hold on
polarplot([alpha, alpha(1)], [pb_fp1fp2_TD_proportions, pb_fp1fp2_TD_proportions(1)],'-s','LineWidth',2,'Color',[0.4660 0.6740 0.1880]);
title('FP1/2 phase bias');
rlim([0 .12]);
legend({'ASD','TD'})
saveas(f,'/Volumes/Flem/ABBCT T1/Images/Phase bias max bin in clusters/fp2fp2.pdf');


%%%%% FP1/FP2 [1,3] -- ASD only clusters %%%%%

x    = ASDonly_clusters(:,:,[1,3]);
idxs = find(x ~= 0);
[y1, y2, y3] = ind2sub([21 10 2],idxs);

% ASD
curr  = ASD_amp_dist(:,:,:,[1,3],:);
count = 0;
proportions = zeros(size(alpha));
for p = 1:size(curr,5)
    if isnan(curr(1,1,1,1,p)); continue; end
    count = count + 1;
    for i = 1:size(y1,1)
        bins = squeeze(curr(y1(i),y2(i),:,y3(i),p));
        [~, idx] = max(mean(bins,2));
        proportions(idx) = proportions(idx) + 1;
    end
end
pb_fp1fp2_ASDonly_proportions = proportions / (count * length(y1));

% TD
curr  = TD_amp_dist(:,:,:,[1,3],:);
count = 0;
proportions = zeros(size(alpha));
for p = 1:size(curr,5)
    if isnan(curr(1,1,1,1,p)); continue; end
    count = count + 1;
    for i = 1:size(y1,1)
        bins = squeeze(curr(y1(i),y2(i),:,y3(i),p));
        [~, idx] = max(mean(bins,2));
        proportions(idx) = proportions(idx) + 1;
    end
end
pb_fp1fp2_ASDonly_TD_proportions = proportions / (count * length(y1));

figure;
f = polarplot([alpha, alpha(1)],[pb_fp1fp2_ASDonly_proportions, pb_fp1fp2_ASDonly_proportions(1)],'-s','LineWidth',2,'Color',[0.8500 0.3250 0.0980]);
hold on
polarplot([alpha, alpha(1)], [pb_fp1fp2_ASDonly_TD_proportions, pb_fp1fp2_ASDonly_TD_proportions(1)],'-s','LineWidth',2,'Color',[0.4660 0.6740 0.1880]);
rlim([0 .12]);
title('FP1/2 phase bias ASD only');
legend({'ASD','TD'});
saveas(f,'/Volumes/Flem/ABBCT T1/Images/FINAL phase bias max bin in clusters/fp1fp2_ASDonly_bothgroups.pdf');


%%%%%%%% T3/T4 [7,16] -- ASD only clusters %%%%%%

x    = ASDonly_clusters(:,:,[7,16]);
idxs = find(x ~= 0);
[y1, y2, y3] = ind2sub([21 10 2],idxs);

% ASD
curr  = ASD_amp_dist(:,:,:,[7,16],:);
count = 0;
proportions = zeros(size(alpha));
for p = 1:size(curr,5)
    if isnan(curr(1,1,1,1,p)); continue; end
    count = count + 1;
    for i = 1:size(y1,1)
        bins = squeeze(curr(y1(i),y2(i),:,y3(i),p));
        [~, idx] = max(mean(bins,2));
        proportions(idx) = proportions(idx) + 1;
    end
end
pb_t3t4_ASDonly_proportions = proportions / (count * length(y1));

% TD
curr  = TD_amp_dist(:,:,:,[7,16],:);
count = 0;
proportions = zeros(size(alpha));
for p = 1:size(curr,5)
    if isnan(curr(1,1,1,1,p)); continue; end
    count = count + 1;
    for i = 1:size(y1,1)
        bins = squeeze(curr(y1(i),y2(i),:,y3(i),p));
        [~, idx] = max(mean(bins,2));
        proportions(idx) = proportions(idx) + 1;
    end
end
pb_t3t4_ASDonly_TD_proportions = proportions / (count * length(y1));

figure;
f = polarplot([alpha, alpha(1)], [pb_t3t4_ASDonly_proportions, pb_t3t4_ASDonly_proportions(1)],'-s','LineWidth',2,'Color',[0.8500 0.3250 0.0980]);
hold on
polarplot([alpha, alpha(1)], [pb_t3t4_ASDonly_TD_proportions, pb_t3t4_ASDonly_TD_proportions(1)],'-s','LineWidth',2,'Color',[0.4660 0.6740 0.1880]);
rlim([0 .12]);
title('T3/4 phase bias ASD only');
legend({'ASD','TD'});
saveas(f,'/Volumes/Flem/ABBCT T1/Images/FINAL phase bias max bin in clusters//t3t4_bothgroups.pdf');

%% per-participant bin proportion at specific phase angles -> outcomes table

% For each participant, save the proportion of amplitude in the phase bins
% nearest to 70 degrees (bin 13) and -130 degrees (bin 3) for each
% cluster region of interest.

for index = 1:size(outcomes,1)

    disp(index)

    id = outcomes.Participant(index);
    dx = outcomes.ASD(index);
    disp(id);

    if dx == 1
        idx       = find(strcmp(ASD_order_dist,id{1}));
        idx_MInorm = find(strcmp(ASD_order,id{1}));
        if isempty(idx); continue; end
        curr_dist   = squeeze(ASD_amp_dist(:,:,:,:,idx));
        curr_MInorm = squeeze(ASD_MInorm(:,:,:,idx_MInorm));
        ASD_count = ASD_count + 1;
    elseif dx == 0
        idx       = find(strcmp(TD_order_dist,id{1}));
        idx_MInorm = find(strcmp(TD_order,id{1}));
        if isempty(idx); continue; end
        curr_dist   = squeeze(TD_amp_dist(:,:,:,:,idx));
        curr_MInorm = squeeze(TD_MInorm(:,:,:,idx_MInorm));
        TD_count = TD_count + 1;
    end

    if isnan(curr_dist(1,1,1,1))
        disp('continuing');
        continue;
    end

    %%% posterior %%%%
    x    = overlap_clusters(:,:,[8,13,9,14,10,11,12]);
    idxs = find(x ~= 0);
    [y1, y2, y3] = ind2sub([21 10 7],idxs);
    curr = curr_dist(:,:,:,[8,13,9,14,10,11,12]);

    bin_count = 0;
    for i = 1:size(y1,1)
        bin_count = bin_count + squeeze(curr(y1(i),y2(i),13,y3(i)));
    end
    outcomes.Posterior_70d(index) = bin_count/length(y1);

    bin_count = 0;
    for i = 1:size(y1,1)
        bin_count = bin_count + squeeze(curr(y1(i),y2(i),3,y3(i)));
    end
    outcomes.Posterior_neg130d(index) = bin_count/length(y1);

    %%% anterior %%%
    x    = overlap_clusters(:,:,[1,2,3,4,5,17,18]);
    idxs = find(x ~= 0);
    [y1, y2, y3] = ind2sub([21 10 7],idxs);
    curr = curr_dist(:,:,:,[1,2,3,4,5,17,18]);

    bin_count = 0;
    for i = 1:size(y1,1)
        bin_count = bin_count + squeeze(curr(y1(i),y2(i),3,y3(i)));
    end
    outcomes.Anterior_neg130d(index) = bin_count/length(y1);

    bin_count = 0;
    for i = 1:size(y1,1)
        bin_count = bin_count + squeeze(curr(y1(i),y2(i),13,y3(i)));
    end
    outcomes.Anterior_70d(index) = bin_count/length(y1);

    %%% fp1/fp2 overlap %%%
    x    = overlap_clusters(:,:,[1,3]);
    idxs = find(x ~= 0);
    [y1, y2, y3] = ind2sub([21 10 2],idxs);
    curr = curr_dist(:,:,:,[1,3]);

    bin_count = 0;
    for i = 1:size(y1,1)
        bin_count = bin_count + squeeze(curr(y1(i),y2(i),3,y3(i)));
    end
    outcomes.fp1fp2_overlap_neg130d(index) = bin_count/length(y1);

    bin_count = 0;
    for i = 1:size(y1,1)
        bin_count = bin_count + squeeze(curr(y1(i),y2(i),13,y3(i)));
    end
    outcomes.fp1fp2_overlap_70d(index) = bin_count/length(y1);

    %%% fp1/fp2 ASD only %%%
    x    = ASDonly_clusters(:,:,[1,3]);
    idxs = find(x ~= 0);
    [y1, y2, y3] = ind2sub([21 10 2],idxs);
    curr = curr_dist(:,:,:,[1,3]);

    bin_count = 0;
    for i = 1:size(y1,1)
        bin_count = bin_count + squeeze(curr(y1(i),y2(i),3,y3(i)));
    end
    outcomes.fp1fp2_ASDonly_neg130d(index) = bin_count/length(y1);

    bin_count = 0;
    for i = 1:size(y1,1)
        bin_count = bin_count + squeeze(curr(y1(i),y2(i),13,y3(i)));
    end
    outcomes.fp1fp2_ASDonly_70d(index) = bin_count/length(y1);

end

writetable(outcomes,'/Users/flemingpeck/Dropbox (BCH)/BCH/Levin Lab/ABCCT/PAC/T2_cluster_bin_proportion_allfreqpairs.xlsx');

%% calc_phase_bins helper analysis
% this is to look at average hf amplitude in each lf phase bin
% wasn't too fruitful :/

x    = overlap_clusters(:,:,[8,13,9,14,10,11,12]);
idxs = find(x ~= 0);
[y1, y2, y3] = ind2sub([21 10 7],idxs);

curr_ASD = ASD_amp_dist(:,:,:,[8,13,9,14,10,11,12],:);
ASD_dist = calc_phase_bins(curr_ASD, y1, y2, y3);

curr_TD = TD_amp_dist(:,:,:,[8,13,9,14,10,11,12],:);
TD_dist = calc_phase_bins(curr_TD, y1, y2, y3);

figure;
f = polarplot(alpha, ASD_dist);
hold on
polarplot(alpha, TD_dist);
title('Posterior channels')
saveas(f,'/Volumes/Flem/ABBCT T1/Images/Phase bias cluster averages/posterior.pdf')

% anterior channels [1,2,3,4,5,17,18]
x    = overlap_clusters(:,:,[1,2,3,4,5,17,18]);
idxs = find(x ~= 0);
[y1, y2, y3] = ind2sub([21 10 7],idxs);

curr_ASD = ASD_amp_dist(:,:,:,[1,2,3,4,5,17,18],:);
ASD_dist = calc_phase_bins(curr_ASD, y1, y2, y3);

curr_TD = TD_amp_dist(:,:,:,[1,2,3,4,5,17,18],:);
TD_dist = calc_phase_bins(curr_TD, y1, y2, y3);

figure;
f = polarplot(alpha, ASD_dist);
hold on
polarplot(alpha, TD_dist);
title('Anterior channels')
saveas(f,'/Volumes/Flem/ABBCT T1/Images/Phase bias cluster averages/anterior.pdf')

% FP1/FP2 [1,3] -- overlap
x    = overlap_clusters(:,:,[1,3]);
idxs = find(x ~= 0);
[y1, y2, y3] = ind2sub([21 10 7],idxs);

curr_ASD = ASD_amp_dist(:,:,:,[1,3],:);
ASD_dist = calc_phase_bins(curr_ASD, y1, y2, y3);

curr_TD = TD_amp_dist(:,:,:,[1,3],:);
TD_dist = calc_phase_bins(curr_TD, y1, y2, y3);

figure;
polarplot(alpha, ASD_dist);
hold on
polarplot(alpha, TD_dist);

% FP1/FP2 [1,3] -- ASD only cluster
x    = ASDonly_clusters(:,:,[1,3]);
idxs = find(x ~= 0);
[y1, y2, y3] = ind2sub([21 10 7],idxs);

curr_ASD = ASD_amp_dist(:,:,:,[1,3],:);
ASD_dist = calc_phase_bins(curr_ASD, y1, y2, y3);

figure;
polarplot(alpha, ASD_dist);

% T3/T4 [7,16] -- ASD only cluster
x    = ASDonly_clusters(:,:,[7,16]);
idxs = find(x ~= 0);
[y1, y2, y3] = ind2sub([21 10 7],idxs);

curr_ASD = ASD_amp_dist(:,:,:,[7,16],:);
ASD_dist = calc_phase_bins(curr_ASD, y1, y2, y3);

figure;
polarplot(alpha, ASD_dist);
