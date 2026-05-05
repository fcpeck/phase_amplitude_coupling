% Author: Fleming Peck

% Restricted ASD analysis: subsample ASD down to TD n (104) and run
% cluster permutation test. Repeat 5 times (r1-r5) to check stability.

% Assumes ASD_MIraw, ASD_MIsurr are in workspace

chan_labels = ["FP2","Fz","FP1","F3","F7","C3","T3","P3","T5","Pz","O1","O2","P4","T6","C4","T4","F8","F4"];

%% randomly subsample ASD to match TD n (104)

idxs = find(~isnan(ASD_MIraw(1,1,1,:)));

rands    = randperm(211);
rands    = rands(1:104);
rand_idxs = idxs(rands);

r_ASD_MIraw  = ASD_MIraw(:,:,:,rand_idxs);
r_ASD_MIsurr = ASD_MIsurr(:,:,:,rand_idxs);

%% t-test: MIraw vs MIsurr for subsampled ASD

r_ASD_sig_points = nan(size(r_ASD_MIsurr,1),size(r_ASD_MIsurr,2),size(r_ASD_MIsurr,3));

for hf = 1:size(r_ASD_MIsurr,1)
    for lf = 1:size(r_ASD_MIsurr,2)
        for ch = 1:size(r_ASD_MIsurr,3)

            x = squeeze(r_ASD_MIraw(hf, lf, ch,:));
            y = squeeze(r_ASD_MIsurr(hf, lf, ch,:));
            [h,~,~,~] = ttest2(x, y);
            r_ASD_sig_points(hf, lf, ch) = h;

        end
    end
end

% zero out pairs with overlapping frequencies
r_ASD_sig_points(1:6,:,:) = 0;
r_ASD_sig_points(7,3:end,:) = 0;
r_ASD_sig_points(8,5:end,:) = 0;
r_ASD_sig_points(9,7:end,:) = 0;
r_ASD_sig_points(10,9:end,:) = 0;

%% identify clusters

r_ASD_clusters = nan(21,10,18);
for ch = 1:18
    r_ASD_clusters(:,:,ch) = bwlabel(r_ASD_sig_points(:,:,ch),4);
end

r_ASD_cluster_stats = {};
for ch = 1:18
    board = r_ASD_clusters(:,:,ch);
    cluster_count = 0;
    for c = 1:max(max(board))
        cluster = (board == c);
        r_ASD_cluster_stats{ch,cluster_count+1} = sum(sum(cluster));
        cluster_count = cluster_count + 1;
    end
end

%% permutation test

r_ASD_cluster_dist = [nan];

% 1000 iterations
for round = 1:1000

    r_ASD_num_flip = randi([1 size(r_ASD_MIraw,4)]);

    disp('ASD flip:');
    disp(r_ASD_num_flip);

    r_ASD_idxs = randperm(size(r_ASD_MIraw,4));
    r_ASD_flip = r_ASD_idxs(1:r_ASD_num_flip);
    r_ASD_same = r_ASD_idxs(r_ASD_num_flip+1:end);

    r_ASD_curr_MIraw  = cat(4, r_ASD_MIraw(:,:,:,r_ASD_same),  r_ASD_MIsurr(:,:,:,r_ASD_flip));
    r_ASD_curr_MIsurr = cat(4, r_ASD_MIraw(:,:,:,r_ASD_flip),  r_ASD_MIsurr(:,:,:,r_ASD_same));

    r_ASD_curr = nan(size(r_ASD_MIsurr,1),size(r_ASD_MIsurr,2),size(r_ASD_MIsurr,3));

    for hf = 1:size(r_ASD_MIsurr,1)
        for lf = 1:size(r_ASD_MIsurr,2)
            for ch = 1:size(r_ASD_MIsurr,3)

                x = squeeze(r_ASD_curr_MIraw(hf, lf, ch,:));
                y = squeeze(r_ASD_curr_MIsurr(hf, lf, ch,:));
                [h,~,~,~] = ttest2(x, y);
                r_ASD_curr(hf, lf, ch) = h;

            end
        end
    end

    % zero out pairs with overlapping frequencies
    r_ASD_curr(1:6,:,:) = 0;
    r_ASD_curr(7,3:end,:) = 0;
    r_ASD_curr(8,5:end,:) = 0;
    r_ASD_curr(9,7:end,:) = 0;
    r_ASD_curr(10,9:end,:) = 0;

    r_ASD_curr_clusters = nan(21,10,18);
    for ch = 1:18
        r_ASD_curr_clusters(:,:,ch) = bwlabel(r_ASD_curr(:,:,ch),4);
    end

    for ch = 1:18
        board = r_ASD_curr_clusters(:,:,ch);
        for c = 1:max(max(board))
            cluster_size = sum(sum(board == c));
            r_ASD_cluster_dist = cat(1,r_ASD_cluster_dist,cluster_size);
        end
    end

    disp(round);
end

%% threshold clusters (95th percentile)

r_ASD_clusters_sorted   = sort(r_ASD_cluster_dist(2:end));
r_ASD_cluster_threshold = r_ASD_clusters_sorted(floor(length(r_ASD_clusters_sorted)*.95));

r_ASD_sig_clusters_idx = cellfun(@(x)sum(x>r_ASD_cluster_threshold),r_ASD_cluster_stats);
r_ASD_sig_clusters = zeros(21,10,18);

for ch = 1:18
    ch_clusters  = r_ASD_sig_clusters_idx(ch,:);
    cluster_idxs = find(ch_clusters>0);
    for c_i = 1:length(cluster_idxs)
        r_ASD_sig_clusters(:,:,ch) = r_ASD_sig_clusters(:,:,ch) + (r_ASD_clusters(:,:,ch) == cluster_idxs(c_i))*1;
    end
end

%% save

cd('/Volumes/Flem/ABBCT T1/PAC analysis variables');
save('r5_ASD_clusters.mat','r_ASD_sig_clusters','rand_idxs','r_ASD_cluster_threshold',...
    'r_ASD_clusters_sorted');

%% plot restricted ASD cluster maps (r1-r5)

load('r1_ASD_clusters.mat'); r1_clusters = r_ASD_sig_clusters;
load('r2_ASD_clusters.mat'); r2_clusters = r_ASD_sig_clusters;
load('r3_ASD_clusters.mat'); r3_clusters = r_ASD_sig_clusters;
load('r4_ASD_clusters.mat'); r4_clusters = r_ASD_sig_clusters;
load('r5_ASD_clusters.mat'); r5_clusters = r_ASD_sig_clusters;

cd('/Volumes/Flem/ABBCT T1/Images/Restricted ASD maps')

f = load('/Volumes/Flem/ABBCT T1/pac_8.20.20/A04H6847_20170811_pac_results.mat');

all_r_clusters = {r1_clusters, r2_clusters, r3_clusters, r4_clusters, r5_clusters};

for ch = 1:18
    for r = 1:5
        im = all_r_clusters{r}(:,:,ch);
        fig = figure;
        all = heatmap(flipud(im),'Colormap',pink,'XData',f.comodulogram_column_headers,'YData',flipud(f.comodulogram_row_headers), ...
            'XLabel','Phase Frequency (Hz)','YLabel','Amplitude Frequency (Hz)','Title',chan_labels(ch),...
            'ColorLimits',[0 1.5]);
        saveas(all,strcat(chan_labels(ch),sprintf('_r%d_clusters',r),'.png'));
    end
end
