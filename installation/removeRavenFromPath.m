function removeRavenFromPath()
% removeRavenFromPath
%   This function removes all RAVEN directories and subdirectories from the
%   MATLAB path and saves the path. The RAVEN folder itself is kept. Only
%   RAVEN 2 is removed, a RAVEN 3 on the path is left alone. If RAVEN 2 is in
%   the MATLAB Add-Ons folder, a warning states how to remove it completely.
%
% Usage: removeRavenFromPath()

% RAVEN 2 has ravenCobraWrapper in struct_conversion, RAVEN 3 in src/conversion
currPath  = transpose(strsplit(path(),pathsep));
isRaven   = endsWith(currPath,'struct_conversion') & ...
    cellfun(@(x) exist(fullfile(x,'ravenCobraWrapper.m'),'file')==2,currPath);
ravenPath = unique(regexprep(currPath(isRaven),'[\\/]struct_conversion$',''));
if isempty(ravenPath)
    return
end

% Remove from path
ravenSubDirs = currPath(ismember(currPath,ravenPath) | startsWith(currPath,strcat(ravenPath,filesep)));
rmpath(ravenSubDirs{:});
savepath;

addOnDir = ravenPath(contains(ravenPath,'MATLAB Add-Ons'));
for i=1:numel(addOnDir)
    warning('RAVEN:addOnFolder',['RAVEN 2 is removed from the MATLAB path, but its files are still in the '...
        'MATLAB Add-Ons folder. If RAVEN 2 is listed under Add-Ons > Manage Add-Ons, uninstall it '...
        'there. Afterwards, delete this folder if it still exists: %s'],addOnDir{i});
end
end
