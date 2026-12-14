% In this script, the results of the time-varying phase synchronization
% analysis on rs-fMRI data from the HCP are extracted

clear
clc
close all

path_data = 'C:\Users\100063082\Desktop\MSWD_Mohameds_idea\results\COSDELPHI';
path_results = 'C:\Users\100063082\Desktop\MSWD_Mohameds_idea\results\Kmeans';
path_phenotypics = 'C:\Users\100063082\Desktop\prepare_ADHD200_ABIDE_phenotypics\hcp_phenotypics.csv';
data_dir = dir(path_data);

signal_length = 1200;
visit = 'rest1';
numICs = 100;
indx = nchoosek(1:numICs,2);
save_res = false;

phenotypic = readtable(path_phenotypics);
ids = table2array(phenotypic(:,1));
age = string(table2array(phenotypic(:,5)));
for i = 1:length(age)
    temp = convertStringsToChars(age(i));
    if str2num(temp(1:2)) <= 26
        ages(i) = 0;
    else
        ages(i) = 1;
    end
end


%% Load TVPS data and concatenate them across young
flag = true;
count = 0;
for i = 1:length(data_dir) - 2
    name = data_dir(i+2).name;
    name = name(16:end-4);
    load(fullfile(path_data, data_dir(i+2).name));
    pos = find(ids == str2num(name));
    if ages(pos) == 0
        if flag
            COSDELPHI_young = COSDELPHI;
            flag = false;
        else
            COSDELPHI_young = cat(1,COSDELPHI_young,COSDELPHI);
        end
        count = count + 1;
    end
    if count == 50
        break;
    end
end

%% Load TVPS data and concatenate them across old
flag = true;
count = 0;
for i = 1:length(data_dir) - 2
    name = data_dir(i+2).name;
    name = name(16:end-4);
    load(fullfile(path_data, data_dir(i+2).name));
    pos = find(ids == str2num(name));
    if ages(pos) == 1
        if flag
            COSDELPHI_old = COSDELPHI;
            flag = false;
        else
            COSDELPHI_old = cat(1,COSDELPHI_old,COSDELPHI);
        end
        count = count + 1;
    end
    if count == 50
        break;
    end
end
%% Find optimal number of clusters
% We found that optimal number of clusters is 2. To validate this,
% uncomment the following lines of code


% E_young = evalclusters(squeeze(COSDELPHI_young),'kmeans','silhouette','klist',[2:5]);
% DBI_young = E_young.OptimalK;
DBI_young = 2;
% Inspected: 2,3,4,5
% 0.0345, 0.0264, 0.0238, 0.0148
% OptimalK: 2

% E_old = evalclusters(squeeze(COSDELPHI_old),'kmeans','silhouette','klist',[2:5]);
% DBI_old = E_old.OptimalK;
DBI_old = 2;
% Inspected: 2,3,4,5
% 0.0371, 0.0289, 0.0193, 0.0163
% OptimalK: 2


%% Perform clustering and get the centroids and the clustered data
if ~exist(fullfile(path_results,'mean_C_young.mat'))
    [~,C_init_young,sumd_young] = kmeans(squeeze(COSDELPHI_young),DBI_young,'MaxIter',150,'Start','sample','Replicates',10); % replicates default 200, MaxIter 150, replicates 10
    [mean_idx_young,mean_C_young] = kmeans(squeeze(COSDELPHI_young),DBI_young,'MaxIter',500,'Start',C_init_young); %1000 default
    save(fullfile(path_results,'mean_C_young.mat'), 'mean_idx_young', 'mean_C_young');
else
    load(fullfile(path_results,'mean_C_young.mat'));
end

if ~exist(fullfile(path_results,'mean_C_old.mat'))
    [~,C_init_old,sumd_old] = kmeans(squeeze(COSDELPHI_old),DBI_old,'MaxIter',150,'Start','sample','Replicates',10); % replicates default 200, MaxIter 150, replicates 10
    [mean_idx_old,mean_C_old] = kmeans(squeeze(COSDELPHI_old),DBI_old,'MaxIter',500,'Start',C_init_old); %1000 default
    save(fullfile(path_results,'mean_C_old.mat'), 'mean_idx_old', 'mean_C_old');
else
    load(fullfile(path_results,'mean_C_old.mat'));
end

count_young = 0;
for i = 1:length(mean_idx_young)-1
    if mean_idx_young(i) ~= mean_idx_young(i+1)
        count_young = count_young + 1;
    end
end

count_old = 1;
for i = 1:length(mean_idx_old)-1
    if mean_idx_old(i) ~= mean_idx_old(i+1)
        count_old = count_old + 1;
    end
end

%% Count short state transitions
count = 1;
for i = 1:signal_length:length(mean_idx_young)
    diff_states = diff(mean_idx_young(i:i+signal_length-1));
    pos = find(diff_states ~= 0);
    pos = [1;pos;signal_length];
    count_0_15_sec_young(count) = length(pos);
    % diff_poss = diff(pos);
    % count_0_15_sec_young(count) = sum((diff_poss>0).*(diff_poss<=21));
    count = count + 1;
    clear pos
end

count = 1;
for i = 1:signal_length:length(mean_idx_old)
    diff_states = diff(mean_idx_old(i:i+signal_length-1));
    pos = find(diff_states ~= 0);
    pos = [1;pos;signal_length];
    count_0_15_sec_old(count) = length(pos);
    % diff_poss = diff(pos);
    % count_0_15_sec_old(count) = sum((diff_poss>0).*(diff_poss<=21));
    count = count + 1;
    clear pos
end

disp(['Young total biologically implausible transitions: ', num2str(sum(count_0_15_sec_young))])
disp(['Old total biologically implausible transitions: ', num2str(sum(count_0_15_sec_old))])


%% Bootstrap analysis to show that the centroids/brain states are robust
if ~exist(fullfile(path_results, 'mean_C_young_btsrp.mat'))
    for i = 1:25
        N = randperm(50,20);
        mask_young = zeros(size(COSDELPHI_young,1),1);
        for n = N
            start = (n-1)*signal_length+1;
            endd = signal_length*n;
            mask_young(start:endd) = 1;
        end
        mask_old = zeros(size(COSDELPHI_old,1),1);
        for n = N
            start = (n-1)*signal_length+1;
            endd = signal_length*n;
            mask_old(start:endd) = 1;
        end
        COSDELPHI_young_btsrp = COSDELPHI_young(logical(mask_young),:);
        COSDELPHI_old_btsrp = COSDELPHI_old(logical(mask_old),:);
        if ~exist(fullfile(path_results,'mean_C_young_btsrp.mat'))
            [~,C_init_young,sumd_young] = kmeans(squeeze(COSDELPHI_young_btsrp),DBI_young,'MaxIter',150,'Start','sample','Replicates',10); % replicates default 200, MaxIter 150, replicates 10
            [mean_idx_young_bstrp{i},mean_C_young_bstrp{i}] = kmeans(squeeze(COSDELPHI_young_btsrp),DBI_young,'MaxIter',500,'Start',C_init_young); %1000 default
        end
        if ~exist(fullfile(path_results,'mean_C_old_btsrp.mat'))
            [~,C_init_old,sumd_old] = kmeans(squeeze(COSDELPHI_old_btsrp),DBI_old,'MaxIter',150,'Start','sample','Replicates',10); % replicates default 200, MaxIter 150, replicates 10
            [mean_idx_old_bstrp{i},mean_C_old_bstrp{i}] = kmeans(squeeze(COSDELPHI_old_btsrp),DBI_old,'MaxIter',500,'Start',C_init_old); %1000 default
        end
        disp(i)
    end
    if ~exist(fullfile(path_results,'mean_C_young_btsrp.mat'))
        save(fullfile(path_results,'mean_C_young_btsrp.mat'),"mean_C_young_bstrp","mean_idx_young_bstrp")
    end
    if ~exist(fullfile(path_results,'mean_C_old_btsrp.mat'))
        save(fullfile(path_results,'mean_C_old_btsrp.mat'),"mean_C_old_bstrp","mean_idx_old_bstrp")
    end
else
    if ~exist(fullfile(path_results, "mean_C_young_bstrp"))
        load(fullfile(path_results,'mean_C_young_btsrp.mat'))
    end
    if ~exist(fullfile(path_results, "mean_C_old_bstrp"))
        load(fullfile(path_results,'mean_C_old_btsrp.mat'))
    end
end



%% Bootstrap states change
count_young_bstrp = [];
count_old_bstrp = [];
for j = 1:25
    count = 0;
    for i = 1:length(mean_idx_young_bstrp{j})-1
        if mean_idx_young_bstrp{j}(i) ~= mean_idx_young_bstrp{j}(i+1)
            count = count + 1;
        end
    end
    count_young_bstrp = [count_young_bstrp, count];
    
    count = 0;
    for i = 1:length(mean_idx_old_bstrp{j})-1
        if mean_idx_old_bstrp{j}(i) ~= mean_idx_old_bstrp{j}(i+1)
            count = count + 1;
        end
    end
    count_old_bstrp = [count_old_bstrp, count];
end


%% Bootstrap state duration
state_duration_young = [];
state_duration_old = [];
state1_duration_young = [];
state1_duration_old = [];
state2_duration_young = [];
state2_duration_old = [];
for j = 1:25    
    for i = 1:signal_length:length(mean_idx_young_bstrp{j})
        diff_states = diff(mean_idx_young_bstrp{j}(i:i+signal_length-1));
        pos = find(diff_states ~= 0);
        pos = [1;pos;signal_length];
        diff_poss = diff(pos);
        state_duration_young = [state_duration_young; diff_poss];
        for n = 1:length(pos)-1
            if pos(n) == 1
                if mean_idx_young_bstrp{j}(pos(n)) == 1
                    state1_duration_young = [state1_duration_young; pos(n+1) - pos(n)];
                else
                    state2_duration_young = [state2_duration_young; pos(n+1) - pos(n)];
                end
            else
                if mean_idx_young_bstrp{j}(pos(n)+1) == 1
                    state1_duration_young = [state1_duration_young; pos(n+1) - (pos(n)+1)];
                else
                    state2_duration_young = [state2_duration_young; pos(n+1) - (pos(n)+1)];
                end
            end
        end
        clear pos
    end
    
    for i = 1:signal_length:length(mean_idx_old_bstrp{j})
        diff_states = diff(mean_idx_old_bstrp{j}(i:i+signal_length-1));
        pos = find(diff_states ~= 0);
        pos = [1;pos;signal_length];
        diff_poss = diff(pos);
        state_duration_old = [state_duration_old; diff_poss];
        for n = 1:length(pos)-1
            if pos(n) == 1
                if mean_idx_old_bstrp{j}(pos(n)) == 1
                    state1_duration_old = [state1_duration_old; pos(n+1) - pos(n)];
                else
                    state2_duration_old = [state2_duration_old; pos(n+1) - pos(n)];
                end
            else
                if mean_idx_old_bstrp{j}(pos(n)+1) == 1
                    state1_duration_old = [state1_duration_old; pos(n+1) - (pos(n)+1)];
                else
                    state2_duration_old = [state2_duration_old; pos(n+1) - (pos(n)+1)];
                end
            end
        end
        clear pos
    end
end

%% Bootstrap number of state changes
NoS_changes_young = [];
NoS_changes_old = [];
for j = 1:25
    count_young = 0;
    for i = 1:length(mean_idx_young_bstrp{j})-1
        if mean_idx_young_bstrp{j}(i) ~= mean_idx_young_bstrp{j}(i+1)
            count_young = count_young + 1;
        end
    end
    NoS_changes_young = [NoS_changes_young; count_young];
    
    count_old = 0;
    for i = 1:length(mean_idx_old_bstrp{j})-1
        if mean_idx_old_bstrp{j}(i) ~= mean_idx_old_bstrp{j}(i+1)
            count_old = count_old + 1;
        end
    end
    NoS_changes_old = [NoS_changes_old; count_old];
end


%% Plot the centroids/brain states for the two methods
figure;
h = tight_subplot(1, DBI_young, [0.001 0.02],[.001 .001],[.05 .1]);
for i = 1:size(mean_C_young,1)
    state = mean_C_young(i,:);
    state_new = eye(numICs,numICs);
    for n = 1:size(indx,1)
        state_new(indx(n,1),indx(n,2)) = state(n);
        state_new(indx(n,2),indx(n,1)) = state(n);
    end
    state_new = state_new(1:end-1,1:end-1);
    for j = 1:size(state_new,1)
        state_new(j,j) = 0;
    end
    axes(h(i));gsplot(state_new);
    set(gca, 'XTick', [], 'YTick', [], 'CLim', [-1 1])
    c = get(gca, 'Children');
    axis square;
    if i == DBI_young
        colorbar(h(i),'Position',[0.93 0.225 0.022 0.548]); caxis([-1 1])
    end
end
if save_res
    exportgraphics(gcf,fullfile(pwd,'plots_real_application_new',['HCP_',visit,'_states_zero_diag_IRCNN.png']),'Resolution',600)
end

figure;
h = tight_subplot(1, DBI_old, [0.001 0.02],[.001 .001],[.05 .1]);
for i = 1:size(mean_C_old,1)
    state = mean_C_old(i,:);
    state_new = eye(numICs,numICs);
    for n = 1:size(indx,1)
        state_new(indx(n,1),indx(n,2)) = state(n);
        state_new(indx(n,2),indx(n,1)) = state(n);
    end
    state_new = state_new(1:end-1,1:end-1);
    for j = 1:size(state_new,1)
        state_new(j,j) = 0;
    end
    axes(h(i));gsplot(state_new);
    set(gca, 'XTick', [], 'YTick', [], 'CLim', [-1 1])
    c = get(gca, 'Children');
    axis square;
    if i == DBI_old
        colorbar(h(i),'Position',[0.93 0.225 0.022 0.548]); caxis([-1 1])
    end
end
if save_res
    exportgraphics(gcf,fullfile(pwd,'plots_real_application_new',['HCP_',visit,'_states_zero_diag_MVMD.png']),'Resolution',600)
end

