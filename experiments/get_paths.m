function P = get_paths()
%GET_PATHS  paths_local if present, else paths_template.
if exist('paths_local', 'file') == 2
    P = paths_local();
else
    P = paths_template();
end
end
