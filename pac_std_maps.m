% Author: Fleming Peck

% Compute standard deviation of MIraw across participants for ASD and TD,
% then plot heatmaps.

% Assumes ASD_MIraw, ASD_MIsurr, TD_MIraw are in workspace
% (from pac_format_data.m or loaded from PAC_analysis_variables.mat)

cd('/Volumes/Flem/ABBCT T1/PAC analysis variables');
load('PAC_analysis_variables.mat')

chan_labels = ["FP2","Fz","FP1","F3","F7","C3","T3","P3","T5","Pz","O1","O2","P4","T6","C4","T4","F8","F4"];

%% compute std across participants

ASD_std = nan(size(ASD_MIsurr,1),size(ASD_MIsurr,2),size(ASD_MIsurr,3));
TD_std  = nan(size(ASD_MIsurr,1),size(ASD_MIsurr,2),size(ASD_MIsurr,3));

for hf = 1:size(ASD_MIsurr,1)
    for lf = 1:size(ASD_MIsurr,2)
        for ch = 1:size(ASD_MIsurr,3)
            ASD_std(hf, lf, ch) = nanstd(squeeze(ASD_MIraw(hf, lf, ch,:)));
            TD_std(hf, lf, ch)  = nanstd(squeeze(TD_MIraw(hf, lf, ch,:)));
        end
    end
end

% zero out pairs with overlapping frequencies
ASD_std(1:6,:,:) = 0;
ASD_std(7,3:end,:) = 0;
ASD_std(8,5:end,:) = 0;
ASD_std(9,7:end,:) = 0;
ASD_std(10,9:end,:) = 0;

TD_std(1:6,:,:) = 0;
TD_std(7,3:end,:) = 0;
TD_std(8,5:end,:) = 0;
TD_std(9,7:end,:) = 0;
TD_std(10,9:end,:) = 0;

%% plot std heatmaps

cd('/Volumes/Flem/ABBCT T1/STD maps')

f = load('/Volumes/Flem/ABBCT T1/pac_8.20.20/A04H6847_20170811_pac_results.mat');

for ch = 1:18

    im = compare_std(:,:,ch);

    figure;
    all = heatmap(flipud(im),'Colormap',fireice(150),'XData',f.comodulogram_column_headers,'YData',flipud(f.comodulogram_row_headers), ...
        'XLabel','Phase Frequency (Hz)','YLabel','Amplitude Frequency (Hz)','Title',chan_labels(ch),...
        'ColorLimits',[min(min(min(compare_std))) abs(min(min(min(compare_std))))]);

    saveas(all,strcat(chan_labels(ch),'_std_compare','.png'));

end
