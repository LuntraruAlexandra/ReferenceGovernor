project_root = fileparts(mfilename('fullpath'));

addpath(project_root);

folders = {
    'nonlinear_model'
    'tests'
    'simulations'
    'linearization'
    'discretization'
    'lqr'
    'reference_governor'
    'explicit_reference_governor'
};

for i = 1:length(folders)
    folder_path = fullfile(project_root, folders{i});

    if isfolder(folder_path)
        addpath(genpath(folder_path));
    end
end