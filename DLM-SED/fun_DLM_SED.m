% _______________________________________________________________________
% fun_DLM_FED.m
%
% Merit functions for different DLM inversion strategies.
%
% Inputs:
%   a        - DLM model parameters
%   BRFmes   - Measured BRF spectra of both leaf sides
%
% Outputs:
%   J        - Value of the merit function
% _______________________________________________________________________

function J = fun_DLM_SED(a, BRFmes)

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

% Second-order derivative - Euclidean distance

mea = diff(BRFmes, 2, 1);
sim = diff(DHRFsim, 2, 1);
J = sum((mea(:,1)-sim(:,1)).^2 + (mea(:,2)-sim(:,2)).^2);
end