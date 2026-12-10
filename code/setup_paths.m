function setup_paths()
%SETUP_PATHS  Adds this code to the MATLAB path and checks PlatEMO.
%
%   PlatEMO (https://github.com/BIMK/PlatEMO) must already be on the path,
%   e.g. addpath(genpath('C:\...\PlatEMO')) before calling this function.

    code = fileparts(mfilename('fullpath'));
    addpath(code);
    addpath(fullfile(code,'algorithms'));
    addpath(fullfile(code,'local_search'));
    addpath(fullfile(code,'experiments'));
    addpath(fullfile(code,'analysis'));

    if exist('ALGORITHM','class') ~= 8 || exist('PROBLEM','class') ~= 8
        error(['PlatEMO was not found on the MATLAB path. Add it first, e.g.\n' ...
               '  addpath(genpath(''<path to PlatEMO>''))']);
    end
end
