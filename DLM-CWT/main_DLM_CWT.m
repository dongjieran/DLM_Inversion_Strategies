% _______________________________________________________________________
% main_DLM_CWT.m
% Version 1 (November 2026)
% Required subroutines: fun_DLM_CWT.m DLM.m
%                       interp2qq.m, dataspecDLM.m, tav_list.txt,
% _______________________________________________________________________

% This script retrieves biochemical traits from the bidirectional reflectance factor (BRF) spectra of dorsiventral leaves using different DLM inversion strategies:
%
% Parameter description in DLM
% Parameters:
% Cab         - Chlorophyll a+b content in ug/cm2
% Car         - Carotenoids content in ug/cm2
% Cw          - Equivalent water thickness in g/cm2 or cm
% Cm          - Leaf dry mass per area (g/cm2)
% Cbrown      - Brown pigments content in arbitrary units
% fair        - Structure parameter containing the proportion of air spaces between two layers.
%               The higher this proportion is, the more internal scattering.
% beta_pigm   - Asymmetry parameter for chlorophyll/carotenoids: the proportion of the total leaf
%               pigments in the palisade layer.
% beta_wdm    - Fraction of water and dry matter in the palisade layer.
% beta_abaxep - Fraction of pigments in the abaxial epidermis.
% abdiff      - 1/90 of diffusion angle of light for abaxial reflectance. 1 is full diffusion;
%               0 is collimated light (no diffusion). This controls the differential scattering of adaxially and abaxially incident light.
% mu          - Roughness term for DHRF simulation in the DLM
% DLM-CWT - Continuous wavelet transform with Euclidean distance
% DLM-FED - First-order derivative with Euclidean distance
% DLM-FMD - First-order derivative with Manhattan distance
% DLM-SED - Second-order derivative with Euclidean distance
% DLM-SMD - Second-order derivative with Manhattan distance
%
% The directional-hemispherical reflectance factor (DHRF) spectra (400-2500 nm with a 1 nm step) are simulated using the DLM model
% (Stuckens et al., 2009).
%
% Reference:
% Stuckens J, Verstraeten W W, Delalieux S, et al. A dorsiventral leaf radiative transfer model: Development, 
% validation, and improved model inversion techniques. Remote Sensing of Environment, 2009, 113(12): 2560-2573.
% The MATLAB code for the DLM model is available at:
% https://artmotoolbox.com/index.php/rtms/rtms-leaf
% _______________________________________________________________________
% DLM Inversion Strategies
% Dongjie Ran, Zhongqiu Sun, Shan Lu, Kenji Omasa
% Mitigating the effects of adaxial-abaxial asymmetry in multi-angular 
% BRF on leaf biochemical trait retrieval using different DLM inversion strategies. Computers and Electronics in Agriculture
% _______________________________________________________________________

clc;
clear;

%% Inversion settings

% Wavelet decomposition scale
cwtScale = 2^4;
%% Load measured BRF spectra
% Set file paths
mainFolder = fileparts(mfilename('fullpath'));

% Add the DLM model and its dependencies
addpath(fullfile(mainFolder, '..', 'Model'));

% Input and output folders
rootFolder = fullfile(mainFolder, '..', 'Datasets', 'DATA');
outputRoot = mainFolder;

if ~exist(outputRoot, 'dir')
    mkdir(outputRoot);
end

files = dir(fullfile(rootFolder, '*.xlsx'));
files = files(~startsWith({files.name}, '~$'));

% Sort files by filename
[~, idx] = sort(lower(string({files.name})));
files = files(idx);

nSamples = numel(files);
sampleNames = {files.name};
% Wavelength range (400-2500 nm with a 1 nm step)
wave = (400:2500)';

% Viewing zenith angles
VZA = [-60 -50 -40 -30 -20 -10 0 10 20 30 50 60];

nAngles = length(VZA);
%% Identify parameter boundaries and initial values

%     Cab Car Cw    Cm    Cbrown fair beta_pigm beta_wdm beta_abaxep abdiff mu
P0 = [40  10  0.01  0.005 0      0.34 0.52      0.44     0.06        0.67   1.19]; % initial value
LB = [0   0   0     0     0      0    0         0        0.001       0       0]; % Lower bounds
UB = [120 30  0.06  0.05  1      1    1         1        0.25        1       2]; % Lower bounds

%% Optimization settings

options = optimoptions('fmincon', ...
    'Algorithm', 'interior-point', ...
    'OptimalityTolerance', 1e-6, ...
    'StepTolerance', 1e-10, ...
    'MaxFunctionEvaluations', 3000, ...
    'MaxIterations', 1000, ...
    'Display', 'off');

%% Model inversion

% Initialize retrieved parameters
parm = nan(nSamples, numel(P0), nAngles);
exitflags = nan(nSamples, nAngles);
sampleNames = {files.name};

for j = 1:nSamples
    disp(sampleNames{j});
    % Load multi-angular BRF spectra
    BRF = xlsread(fullfile(rootFolder, files(j).name));

    % Columns 1-12: adaxial BRF spectra
    % Columns 13-24: abaxial BRF spectra

    for i = 1:nAngles

        disp(VZA(i));       

        % Extract adaxial and abaxial BRF spectra at the same VZA
        BRFmes = BRF(:, [i, i+nAngles]);

        % Define the merit function
        fun = @(a) fun_DLM_CWT(a, BRFmes, cwtScale);

        % Retrieve leaf parameters
        sol = fmincon(fun, P0, [], [], [], [], LB, UB, [], options);

        % Save retrieved parameters
        parm(j,:,i) = sol;

    end
end

%% Save inversion results

save(fullfile(outputRoot,sprintf('DLM-CWT%d_parm.mat', log2(cwtScale))),'parm');