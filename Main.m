close all; clear all; clc
%% Define input parameters
total_time = 1;                 % Total times for solving problem
d = 2;                         % Dimension of optimization problem
NP = 300;                       % Population size
MaxGen = 100;        % Maximum Generation
result = zeros(total_time,d+1); % Repository for saving optimal results
Objf   = @fitness;              % Objective function

%For LQR
LowB = [0 0];     % Lower Bound of Variables
UpB  = [1e9 1e9];     % Upper Bound of Variables

%% Apply BCMO to solve optimization problem
tpad = cputime;                             % Sta
% rt to calculate the elapsed time
for time=1:total_time
    x = BCMO(Objf,NP,MaxGen,d,LowB,UpB);	% Call BCMO solver
    result(time,:) = x;                     % Save the final result obtained by each optimization time
end
%% Save the optimal result
totaltime = (cputime-tpad)          % Print the elapsed time
best = min(result(:,d+1))           % Print the best objective function value
worst = max(result(:,d+1))          % Print the worst objective function value
mean_ = mean(result(:,d+1))         % Print the mean objective function value
std_ = std(result(:,d+1))           % Print the standard deviation of objective function value
save result.mat result mean_ std_;  % Save all information about optimal result
