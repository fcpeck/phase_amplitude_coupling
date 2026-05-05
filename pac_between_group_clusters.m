% Author: Fleming Peck

% Between-group cluster analysis: ASD vs TD comparison on MInorm values.
% Builds the all_MInorm block, runs t-tests, permutation test, thresholds
% clusters, and generates comparison/strength/contrast figures.

% Assumes ASD_MIsurr, ASD_MInorm, TD_MInorm, ASD_sig_clusters,
% TD_sig_clusters are in workspace (from pac_format_data.m +
% pac_within_group_clusters.m, or loaded from saved .mat files)

chan_labels = ["FP2","Fz","FP1","F3","F7","C3","T3","P3","T5","Pz","O1","O2","P4","T6","C4","T4","F8","F4"];

%% build all_MInorm block

src_dir = '/Volumes/LaCie/Levin/PAC/ABCCT T2/pac_t2';
outcomes = readtable('/Users/flemingpeck/Dropbox (BCH)/BCH/Levin Lab/ABCCT/PAC/ABCCT_outcomes.csv');

cd(src_dir);
flist = dir('*.mat');
flist = {flist.name}';

total_count = 0;

for f = 1:size(flist,2)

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

    total_count = total_count + 1;
    all_MInorm(:,:,:,total_count) = zscore_comod{:,:,:};
    all_dx(total_count)  = dx;
    all_ids{total_count} = id;

    clearvars rawmi_comod

end

%% ASD vs TD t-test

ASD_idxs = find(all_dx>0);
TD_idxs  = find(all_dx<1);

compare_sig_points = nan(size(ASD_MIsurr,1),size(ASD_MIsurr,2),size(ASD_MIsurr,3));
compare_pvalues    = nan(size(ASD_MIsurr,1),size(ASD_MIsurr,2),size(ASD_MIsurr,3));
compare_tvalues    = nan(size(ASD_MIsurr,1),size(ASD_MIsurr,2),size(ASD_MIsurr,3));

for hf = 1:size(ASD_MIsurr,1)

    disp('hf = ');
    disp(hf);

    for lf = 1:size(ASD_MIsurr,2)
        for ch = 1:size(ASD_MIsurr,3)

            data = squeeze(all_MInorm(hf, lf, ch,:));
            x = data(TD_idxs);
            y = data(ASD_idxs);

            [h,p,~,stats] = ttest2(x, y);
            compare_sig_points(hf, lf, ch) = h;
            compare_tvalues(hf,lf,ch)      = stats.tstat;
            compare_pvalues(hf,lf,ch)      = p;

        end
    end
end

%% ASD vs TD permutation test

compare_cluster_dist = [nan];

% 1000 iterations
for round = 1:1000

    % permute diagnosis labels
    all_idxs  = randperm(length(all_dx));
    round_dx  = all_dx(all_idxs);
    group1_idxs = find(round_dx>0);
    group2_idxs = find(round_dx<1);

    curr = nan(size(all_MInorm,1),size(all_MInorm,2),size(all_MInorm,3));

    for hf = 1:size(all_MInorm,1)
        for lf = 1:size(all_MInorm,2)
            for ch = 1:size(all_MInorm,3)

                x = squeeze(all_MInorm(hf, lf, ch, group1_idxs));
                y = squeeze(all_MInorm(hf, lf, ch, group2_idxs));
                [h,~,~,~] = ttest2(x, y);
                curr(hf, lf, ch) = h;

            end
        end
    end

    % zero out pairs with overlapping frequencies
    curr(1:6,:,:) = 0;
    curr(7,3:end,:) = 0;
    curr(8,5:end,:) = 0;
    curr(9,7:end,:) = 0;
    curr(10,9:end,:) = 0;

    curr_clusters = nan(21,10,18);
    for ch = 1:18
        curr_clusters(:,:,ch) = bwlabel(curr(:,:,ch),4);
    end

    for ch = 1:18
        board = curr_clusters(:,:,ch);
        for c = 1:max(max(board))
            cluster_size = sum(sum(board == c));
            compare_cluster_dist = cat(1,compare_cluster_dist,cluster_size);
        end
    end

    disp(round);

end

%% threshold

compare_clusters_sorted   = sort(compare_cluster_dist(2:end));
compare_cluster_threshold = compare_clusters_sorted(floor(length(compare_clusters_sorted)*.95));

figure;
histogram(compare_cluster_dist);

%% identify clusters in original data

compare_clusters = nan(21,10,18);
for ch = 1:18
    compare_clusters(:,:,ch) = bwlabel(compare_sig_points(:,:,ch),4);
end

compare_cluster_stats = {};

for ch = 1:18

    board = compare_clusters(:,:,ch);

    disp('channel');
    disp(ch);

    cluster_count = 0;

    for c = 1:max(max(board))

        disp('cluster');
        disp(c);

        cluster = (board == c);
        compare_cluster_stats{ch,cluster_count+1} = sum(sum(cluster));
        cluster_count = cluster_count + 1;

    end

end

%% identify significant clusters

compare_sig_clusters_idx = cellfun(@(x)sum(x>compare_cluster_threshold),compare_cluster_stats);
compare_sig_clusters = zeros(21,10,18);

for ch = 1:18

    ch_clusters  = compare_sig_clusters_idx(ch,:);
    cluster_idxs = find(ch_clusters>0);

    for c_i = 1:length(cluster_idxs)
        compare_sig_clusters(:,:,ch) = compare_sig_clusters(:,:,ch) + (compare_clusters(:,:,ch) == cluster_idxs(c_i))*1;
    end

end

%% plot significant comparison clusters

cd('/Volumes/Flem/ABBCT T1/Cluster maps')

f = load('/Volumes/Flem/ABBCT T1/pac_8.20.20/A04H6847_20170811_pac_results.mat');

for ch = 1:18

    compare_im = compare_sig_clusters(:,:,ch);

    fig = figure;
    all = heatmap(flipud(compare_im),'Colormap',pink,'XData',f.comodulogram_column_headers,'YData',flipud(f.comodulogram_row_headers), ...
        'XLabel','Phase Frequency (Hz)','YLabel','Amplitude Frequency (Hz)','Title',chan_labels(ch),...
        'ColorLimits',[0 1]);
    axs = struct(gca); %ignore warning that this should be avoided
    cb = axs.Colorbar;
    cb.TickLabels = {'None','','Sig'};

    saveas(all,strcat(chan_labels(ch),'_compare_sig_clusters','.png'));

end

%% save

save('PAC_compare_cluster_variables.mat','all_MInorm','all_dx','all_ids',...
    'compare_cluster_dist','compare_cluster_threshold','compare_sig_clusters', ...
    'compare_clusters','compare_cluster_stats','compare_sig_points',...
    'compare_tvalues','compare_pvalues');

%% PAC strength maps with cluster boundaries (ASD)

cd('/Volumes/LaCie/Levin/PAC/Images/T2 PAC Strength')

for ch = 1:18

    x = find(flipud(ASD_sig_clusters(:,:,ch)) == 1);
    [row,col] = ind2sub([21 10],x);
    im  = squeeze(nanmean(ASD_MInorm(:,:,ch,:),4));
    all = figure;
    colormap pink
    imagesc(flipud(im));
    hold on
    map = squeeze(flipud(ASD_sig_clusters(:,:,ch)));
    linewidth = 3;
    color = 'w';

    for k = 1:length(row)

        if col(k) < 10 && map(row(k),col(k)+1) ~= 1
            plot([col(k)+0.5,col(k)+0.5],[row(k)+0.5,row(k)-0.5],'LineWidth',linewidth,'Color',color);
            scatter([col(k)+0.42],[row(k)],'filled','<',color);
        end
        if col(k) > 1 && map(row(k),col(k)-1) ~= 1
            plot([col(k)-0.5,col(k)-0.5],[row(k)+0.5,row(k)-0.5],'LineWidth',linewidth,'Color',color);
            scatter([col(k)-0.42],[row(k)],'filled','>',color);
        end
        if row(k) > 1 && map(row(k)-1,col(k)) ~= 1
            plot([col(k)-0.5,col(k)+0.5],[row(k)-0.5,row(k)-0.5],'LineWidth',linewidth,'Color',color);
            scatter([col(k)],[row(k)-0.3],'filled','v',color);
        end
        if row(k) < 21 && map(row(k)+1,col(k)) ~= 1
            plot([col(k)-0.5,col(k)+0.5],[row(k)+0.5,row(k)+0.5],'LineWidth',linewidth,'Color',color);
            scatter([col(k)],[row(k)+0.3],'filled','^',color);
        end
        if col(k) == 10
            plot([col(k)+0.5,col(k)+0.5],[row(k)+0.5,row(k)-0.5],'LineWidth',linewidth,'Color',color);
            scatter([col(k)+0.42],[row(k)],'filled','<',color);
        end
        if col(k) == 1
            plot([col(k)-0.5,col(k)-0.5],[row(k)+0.5,row(k)-0.5],'LineWidth',linewidth,'Color',color);
            scatter([col(k)-0.42],[row(k)],'filled','>',color);
        end
        if row(k) == 1
            plot([col(k)-0.5,col(k)+0.5],[row(k)-0.5,row(k)-0.5],'LineWidth',linewidth,'Color',color);
            scatter([col(k)],[row(k)-0.3],'filled','v',color);
        end
        if row(k) == 21
            plot([col(k)-0.5,col(k)+0.5],[row(k)+0.5,row(k)+0.5],'LineWidth',linewidth,'Color',color);
            scatter([col(k)],[row(k)+0.3],'filled','^',color);
        end

    end

    set(gca,'YTick',0);
    set(gca,'XTick',0);
    caxis([0, 1.5]);
    saveas(all,strcat(chan_labels(ch),'_ASD_strength_clusters','.png'));

end

% save a standalone colorbar figure
colorbar
saveas(all,'colorbar_strength_clusters.png');

%% ASD - TD strength contrast maps

cd('/Volumes/LaCie/Levin/PAC/Images/T1 PAC Strength Contrast')

for ch = 1:18

    im = nanmean(ASD_MInorm(:,:,ch,:),4) - nanmean(TD_MInorm(:,:,ch,:),4);
    disp(max(max(im)));
    disp(min(min(im)));

    all = figure;
    hAxes = gca;
    imagesc(hAxes,flipud(im));
    colormap(hAxes, redblue(200));
    set(gca,'YTick',0);
    set(gca,'XTick',0);
    caxis([-0.5, 0.5]);
    saveas(all,strcat(chan_labels(ch),'_strength_contrast','.png'));

end

% save a standalone colorbar figure (ch=18 still in scope)
colorbar
saveas(all,'colorbar_strength_contrast.png');
