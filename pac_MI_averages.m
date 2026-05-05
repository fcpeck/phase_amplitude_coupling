% Author: Fleming Peck

% Compute average MInorm within specific cluster regions per participant,
% for specific channel groups (FP1/FP2, O1/O2, T3/T4, anterior, posterior).
% Outputs averages to the outcomes table.

% Assumes ASD_MInorm, TD_MInorm, ASD_order, TD_order,
% ASD_sig_clusters, TD_sig_clusters are in workspace

outcomes = readtable('/Users/flemingpeck/Dropbox (BCH)/BCH/Levin Lab/ABCCT/PAC/ABCCT_outcomes.csv');

ASD_TD_overlap_clusters = TD_sig_clusters .* ASD_sig_clusters;
ASD_noTD_clusters = ((ASD_sig_clusters - TD_sig_clusters) == 1)*1;

ASD_count = 0;
TD_count  = 0;

for index = 1:size(outcomes,1)

    disp(index)

    id = outcomes.Participant(index);
    dx = outcomes.ASD(index);

    if dx == 1

        idx = find(strcmp(ASD_order,id{1}));
        if isempty(idx)
            continue;
        end
        ASD_count = ASD_count + 1;

        MInorm  = squeeze(ASD_MInorm(:,:,:,idx));
        asd_only = MInorm .* ASD_noTD_clusters;
        overlap  = MInorm .* ASD_TD_overlap_clusters;

        % FP1 and FP2 -- ASD only
        x = asd_only(:,:,[1,3]);
        outcomes.ASD_FP1FP2avg(index) = sum(x(:)) / sum(x(:)>0);

        % FP1 and FP2 -- overlap
        x = overlap(:,:,[1,3]);
        outcomes.Overlap_FP1FP2avg(index) = sum(x(:)) / sum(x(:)>0);

        % O1 and O2 -- overlap
        x = overlap(:,:,[11,12]);
        outcomes.Overlap_O1O2avg(index) = sum(x(:)) / sum(x(:)>0);

        % T3 and T4 -- ASD only
        x = asd_only(:,:,[7,16]);
        outcomes.ASD_T3T4avg(index) = sum(x(:)) / sum(x(:)>0);

        % Anterior -- overlap
        x = overlap(:,:,[1,2,3,4,5,17,18]);
        outcomes.OverlapAnteriorAvg(index) = sum(x(:)) / sum(x(:)>0);

        % Posterior -- overlap
        x = overlap(:,:,[8,13,9,14,10,11,12]);
        outcomes.OverlapPosteriorAvg(index) = sum(x(:)) / sum(x(:)>0);

    elseif dx == 0

        idx = find(strcmp(TD_order,id{1}));
        if isempty(idx)
            continue;
        end
        TD_count = TD_count + 1;

        MInorm  = squeeze(TD_MInorm(:,:,:,idx));
        overlap  = MInorm .* ASD_TD_overlap_clusters;
        asd_only = MInorm .* ASD_noTD_clusters;

        % FP1 and FP2 -- overlap
        x = overlap(:,:,[1,3]);
        outcomes.Overlap_FP1FP2avg(index) = sum(x(:)) / sum(x(:)>0);

        % O1 and O2 -- overlap
        x = overlap(:,:,[11,12]);
        outcomes.Overlap_O1O2avg(index) = sum(x(:)) / sum(x(:)>0);

        % Anterior -- overlap
        x = overlap(:,:,[1,2,3,4,5,17,18]);
        outcomes.OverlapAnteriorAvg(index) = sum(x(:)) / sum(x(:)>0);

        % Posterior -- overlap
        x = overlap(:,:,[8,13,9,14,10,11,12]);
        outcomes.OverlapPosteriorAvg(index) = sum(x(:)) / sum(x(:)>0);

        % T3 and T4 -- ASD only
        x = asd_only(:,:,[7,16]);
        outcomes.ASD_T3T4avg(index) = sum(x(:)) / sum(x(:)>0);

        % FP1 and FP2 -- ASD only
        x = asd_only(:,:,[1,3]);
        outcomes.ASD_FP1FP2avg(index) = sum(x(:)) / sum(x(:)>0);

    end

end

writetable(outcomes,'/Users/flemingpeck/Dropbox (BCH)/BCH/Levin Lab/ABCCT/PAC/PAC_MInorm_cluster_averages_revised_allfreqpairs.xlsx');
