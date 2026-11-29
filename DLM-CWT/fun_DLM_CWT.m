% _______________________________________________________________________
% fun_DLM_CWT.m
%
% Merit functions for different DLM inversion strategies.
%
% Inputs:
%   a        - DLM model parameters
%   BRFmes   - Measured BRF spectra of both leaf sides
%   cwtScale - Wavelet decomposition scale
%
% Outputs:
%   J        - Value of the merit function
% _______________________________________________________________________

function J = fun_DLM_CWT(a, BRFmes, cwtScale)

%% DLM parameters

Cab         = a(1);
Car         = a(2);
Cw          = a(3);
Cm          = a(4);
Cbrown      = a(5);
fair        = a(6);
beta_pigm   = a(7);
beta_wdm    = a(8);
beta_abaxep = a(9);
abdiff      = a(10);
mu          = a(11);

absparams = [Cab, Car, Cw, Cm, Cbrown];
strparams = [fair, beta_pigm, beta_wdm, mu, abdiff, beta_abaxep];
%% Simulate DHRF spectra

DHRFsim = DLM(absparams, strparams);
%% Merit functions

% Continuous wavelet transform - Euclidean distance

Wmea_ad = cwt(BRFmes(:,1)', cwtScale, 'mexh');
Wmea_ab = cwt(BRFmes(:,2)', cwtScale, 'mexh');

Wsim_ad = cwt(DHRFsim(:,1)', cwtScale, 'mexh');
Wsim_ab = cwt(DHRFsim(:,2)', cwtScale, 'mexh');

J = sum((Wmea_ad-Wsim_ad).^2 +(Wmea_ab-Wsim_ab).^2);

end