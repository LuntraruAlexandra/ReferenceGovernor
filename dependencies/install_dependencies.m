clc;

deps_dir = fileparts(mfilename('fullpath'));

%%CasADi

if isempty(which('casadi.SX'))

    disp('Installing CasADi...');

    casadi_version = 'casadi-3.8.2-windows64-matlab2018b';
    casadi_dir = fullfile(deps_dir, casadi_version);

    if ~isfolder(casadi_dir)

        url = ['https://github.com/casadi/casadi/releases/' ...
               'download/3.8.2/' casadi_version '.zip'];

        zip_file = fullfile(deps_dir, 'casadi.zip');

        websave(zip_file, url);
        unzip(zip_file, casadi_dir);
        delete(zip_file);

    end

    addpath(casadi_dir);

else
    disp('CasADi already available. Skipping installation.');
end

%%Toolbox Manager

if isempty(which('tbxmanager'))

    disp('Installing Toolbox Manager...');

    tbx_dir = fullfile(deps_dir, 'tbxmanager');

    if ~isfolder(tbx_dir)
        mkdir(tbx_dir);
    end

    websave(fullfile(tbx_dir, 'tbxmanager.m'), ...
        'https://marekwadinger.github.io/tbxmanager/tbxmanager.m');

    addpath(tbx_dir);

else
    disp('Toolbox Manager already available.');
end

%%MPT3

if isempty(which('mpt_init'))

    tbxmanager restorepath

    if isempty(which('mpt_init'))
        disp('Installing MPT3...');
        tbxmanager install mpt
        tbxmanager enable mpt
        tbxmanager restorepath
    end

else
    disp('MPT3 already available. Skipping installation.');
end

rehash toolboxcache
mpt_init;
savepath;