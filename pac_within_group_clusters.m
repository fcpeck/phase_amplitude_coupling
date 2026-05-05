% Author: Fleming Peck

% Within-group cluster analysis: for each group (ASD, TD), test whether
% MIraw > MIsurr at each freq pair/channel using t-test, then run
% permutation test to identify significant clusters.

% Assumes ASD_MIraw, ASD_MIsurr, TD_MIraw, TD_MIsurr are in workspace
% (from pac_format_data.m or loaded from PAC_analysis_variables.mat)

chan_labels = ["FP2","Fz","FP1","F3","F7","C3","T3","P3","T5","Pz","O1","O2","P4","T6","C4","T4","F8","F4"];

%%
% check distributions

count = 1;
figure;
for hf = 1:20
    for lf = 1:10
        x = TD_MIsurr(hf,lf,1,:);
        subplot(20,10,count);
        histogram(x);
        count = count + 1;
    end
end

%% t-test: MIraw vs MIsurr within each group

% For every channel, between every filtered low frequency signal and
% high frequency signal, a t-test was used to compare the MIraw values
% across all files and the mean(MIsurr) values across all files.

ASD_sig_points = nan(size(ASD_MIsurr,1),size(ASD_MIsurr,2),size(ASD_MIsurr,3));
ASD_pvalues    = nan(size(ASD_MIsurr,1),size(ASD_MIsurr,2),size(ASD_MIsurr,3));
ASD_tvalues    = nan(size(ASD_MIsurr,1),size(ASD_MIsurr,2),size(ASD_MIsurr,3));

TD_sig_points = nan(size(ASD_MIsurr,1),size(ASD_MIsurr,2),size(ASD_MIsurr,3));
TD_pvalues    = nan(size(ASD_MIsurr,1),size(ASD_MIsurr,2),size(ASD_MIsurr,3));
TD_tvalues    = nan(size(ASD_MIsurr,1),size(ASD_MIsurr,2),size(ASD_MIsurr,3));

for hf = 1:size(ASD_MIsurr,1)

    disp('hf = ');
    disp(hf);

    for lf = 1:size(ASD_MIsurr,2)
        for ch = 1:size(ASD_MIsurr,3)

            x = squeeze(ASD_MIraw(hf, lf, ch,:));
            y = squeeze(ASD_MIsurr(hf, lf, ch,:));
            [h,p,~,stats] = ttest2(x, y);
            ASD_sig_points(hf, lf, ch) = h;
            ASD_tvalues(hf,lf,ch)      = stats.tstat;
            ASD_pvalues(hf,lf,ch)      = p;

            x = squeeze(TD_MIraw(hf, lf, ch,:));
            y = squeeze(TD_MIsurr(hf, lf, ch,:));
            [h,p,~,stats] = ttest2(x, y);
            TD_sig_points(hf, lf, ch) = h;
            TD_tvalues(hf,lf,ch)      = stats.tstat;
            TD_pvalues(hf,lf,ch)      = p;

        end
    end
end

%% identify clusters

% Data points where the null hypothesis was rejected (p < .05, 2-sided
% t-test) were selected. Adjacent significant points on the same channel
% (in lf or hf) were grouped into clusters (bwlabel, connectivity = 4).

TD_clusters  = nan(21,10,18);
ASD_clusters = nan(21,10,18);

for ch = 1:18
    TD_clusters(:,:,ch)  = bwlabel(TD_sig_points(:,:,ch),4);
    ASD_clusters(:,:,ch) = bwlabel(ASD_sig_points(:,:,ch),4);
end

% count cluster sizes
TD_cluster_stats  = {};
ASD_cluster_stats = {};

for ch = 1:18

    disp('channel');
    disp(ch);

    td_board  = TD_clusters(:,:,ch);
    asd_board = ASD_clusters(:,:,ch);

    td_count  = 0;
    asd_count = 0;

    for c = 1:max(max(td_board))
        cluster = (td_board == c);
        TD_cluster_stats{ch,td_count+1} = sum(sum(cluster));
        td_count = td_count + 1;
    end

    for c = 1:max(max(asd_board))
        cluster = (asd_board == c);
        ASD_cluster_stats{ch,asd_count+1} = sum(sum(cluster));
        asd_count = asd_count + 1;
    end

end

%% permutation test

% initialize cluster distributions
TD_cluster_dist  = [nan];
ASD_cluster_dist = [nan];

% 1000 iterations
for round = 1:1000

    % randomly pick a number of participants to flip
    ASD_num_flip = randi([1 size(ASD_MIraw,4)]);
    TD_num_flip  = randi([1 size(TD_MIraw,4)]);

    disp('TD flip:');  disp(TD_num_flip);
    disp('ASD flip:'); disp(ASD_num_flip);

    % randomly select participants to flip
    TD_idxs  = randperm(size(TD_MIraw,4));
    TD_flip  = TD_idxs(1:TD_num_flip);
    TD_same  = TD_idxs(TD_num_flip+1:end);

    ASD_idxs = randperm(size(ASD_MIraw,4));
    ASD_flip = ASD_idxs(1:ASD_num_flip);
    ASD_same = ASD_idxs(ASD_num_flip+1:end);

    % swap MIraw and MIsurr for flipped participants
    TD_curr_MIraw   = cat(4, TD_MIraw(:,:,:,TD_same),   TD_MIsurr(:,:,:,TD_flip));
    TD_curr_MIsurr  = cat(4, TD_MIraw(:,:,:,TD_flip),   TD_MIsurr(:,:,:,TD_same));
    ASD_curr_MIraw  = cat(4, ASD_MIraw(:,:,:,ASD_same), ASD_MIsurr(:,:,:,ASD_flip));
    ASD_curr_MIsurr = cat(4, ASD_MIraw(:,:,:,ASD_flip), ASD_MIsurr(:,:,:,ASD_same));

    % compute significant values
    ASD_curr = nan(size(ASD_MIsurr,1),size(ASD_MIsurr,2),size(ASD_MIsurr,3));
    TD_curr  = nan(size(ASD_MIsurr,1),size(ASD_MIsurr,2),size(ASD_MIsurr,3));

    for hf = 1:size(ASD_MIsurr,1)
        for lf = 1:size(ASD_MIsurr,2)
            for ch = 1:size(ASD_MIsurr,3)

                x = squeeze(ASD_curr_MIraw(hf, lf, ch,:));
                y = squeeze(ASD_curr_MIsurr(hf, lf, ch,:));
                [h,~,~,~] = ttest2(x, y);
                ASD_curr(hf, lf, ch) = h;

                x = squeeze(TD_curr_MIraw(hf, lf, ch,:));
                y = squeeze(TD_curr_MIsurr(hf, lf, ch,:));
                [h,~,~,~] = ttest2(x, y);
                TD_curr(hf, lf, ch) = h;

            end
        end
    end

    % compute clusters
    TD_curr_clusters  = nan(21,10,18);
    ASD_curr_clusters = nan(21,10,18);

    for ch = 1:18
        TD_curr_clusters(:,:,ch)  = bwlabel(TD_curr(:,:,ch),4);
        ASD_curr_clusters(:,:,ch) = bwlabel(ASD_curr(:,:,ch),4);
    end

    % append cluster sizes to running distributions
    for ch = 1:18

        board = TD_curr_clusters(:,:,ch);
        for c = 1:max(max(board))
            cluster_size = sum(sum(board == c));
            TD_cluster_dist = cat(1,TD_cluster_dist,cluster_size);
        end

        board = ASD_curr_clusters(:,:,ch);
        for c = 1:max(max(board))
            cluster_size = sum(sum(board == c));
            ASD_cluster_dist = cat(1,ASD_cluster_dist,cluster_size);
        end

    end

    disp(round);
    clearvars ASD_num_flip TD_num_flip TD_idxs TD_flip TD_same ASD_idxs ...
        ASD_flip ASD_same TD_curr_MIraw TD_curr_MIsurr ASD_curr_MIraw ...
        ASD_curr_MIsurr ASD_curr TD_curr TD_curr_clusters ASD_curr_clusters
end

%% identify cluster thresholds (95th percentile)

TD_clusters_sorted   = sort(TD_cluster_dist(2:end));
TD_cluster_threshold = TD_clusters_sorted(floor(length(TD_clusters_sorted)*.95));

ASD_clusters_sorted   = sort(ASD_cluster_dist(2:end));
ASD_cluster_threshold = ASD_clusters_sorted(floor(length(ASD_clusters_sorted)*.94));

% identify significant clusters (by size)
ASD_sig_clusters_idx = cellfun(@(x)sum(x>ASD_cluster_threshold),ASD_cluster_stats);
TD_sig_clusters_idx  = cellfun(@(x)sum(x>TD_cluster_threshold),TD_cluster_stats);

ASD_sig_clusters = zeros(21,10,18);
TD_sig_clusters  = zeros(21,10,18);

for ch = 1:18

    ch_clusters  = TD_sig_clusters_idx(ch,:);
    cluster_idxs = find(ch_clusters>0);
    for c_i = 1:length(cluster_idxs)
        TD_sig_clusters(:,:,ch) = TD_sig_clusters(:,:,ch) + (TD_clusters(:,:,ch) == cluster_idxs(c_i))*1;
    end

    ch_clusters  = ASD_sig_clusters_idx(ch,:);
    cluster_idxs = find(ch_clusters>0);
    for c_i = 1:length(cluster_idxs)
        ASD_sig_clusters(:,:,ch) = ASD_sig_clusters(:,:,ch) + (ASD_clusters(:,:,ch) == cluster_idxs(c_i))*1;
    end

end

%% save

cd('/Volumes/LaCie/Levin/PAC/ABCCT T2/t2 PAC variables');
save('v2_PAC_cluster_variables.mat','TD_clusters','TD_cluster_stats','TD_cluster_dist',...
    'TD_sig_points','TD_sig_clusters','ASD_clusters','ASD_cluster_stats',...
    'ASD_cluster_dist','ASD_sig_points','ASD_sig_clusters','TD_cluster_threshold',...
    'ASD_cluster_threshold');

%% plot cluster maps

cd('/Volumes/LaCie/Levin/PAC/Images/T2 Cluster Maps')

% colormap: white = none, green = TD only, orange = ASD only, yellow = both
cmap = [1 1 1; 0.4660 0.6740 0.1880; 0.8500 0.3250 0.0980; 0.9290 0.6940 0.1250];

for ch = 1:18

    td_im  = TD_sig_clusters(:,:,ch);
    asd_im = ASD_sig_clusters(:,:,ch);

    only_td  = ((td_im == 1) & (asd_im ~= 1)) * 1;
    only_asd = ((td_im ~= 1) & (asd_im == 1)) * 2;
    both_im  = ((td_im == 1) & (asd_im == 1)) * 3;
    all      = only_td + only_asd + both_im;

    fig = figure;
    imagesc(flipud(all));
    hAxes = gca;
    colormap(hAxes, cmap);
    set(gca,'YTick',0);
    set(gca,'XTick',0);
    caxis([0, 3]);
    saveas(fig,strcat(chan_labels(ch),'_clusters','.png'));

end
