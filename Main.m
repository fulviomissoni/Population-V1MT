addpath FUNCTIONS
param = config();
RunSimulations          % heavy — writes SIMULATIONS\PlaidAnalysis\... and RDSAnalysis\
CheckSimulations        % decode + angle/velocity error plots (NoNoise folder)
PlotPerceptionResults   % presentation figures incl. sensorimotor section
addpath learning
sensorimotor_learning   % run BY NAME from the repo root; saves SIMULATIONS\Sensorimotor\