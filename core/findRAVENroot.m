function [ravenPath, prevDir] = findRAVENroot()
% findRAVENroot
%   Finds the root of the RAVEN directory by searching for the path to
%   RAVEN2.png. Can also record the current directory, in case a function will
%   use the ravenPath to navigate to a precise folder, and it should return to
%   the previous directory afterwards. See e.g. optimizeProb calling glpk.
%
%   The search starts at the location of this function file and moves up the
%   directory tree. The RAVEN.ravenPath preference is used only if RAVEN2.png
%   is not found there, because RAVEN 3 stores its own location in the same
%   preference.

prevDir = pwd();
ravenPath = fileparts(mfilename('fullpath'));
while ~isfile(fullfile(ravenPath,'RAVEN2.png'))
    ravenPathOld = ravenPath;
    ravenPath = fileparts(ravenPath);
    if strcmp(ravenPathOld,ravenPath)
        if ispref('RAVEN','ravenPath')
            ravenPath = getpref('RAVEN','ravenPath');
            return
        end
        error('Cannot find the RAVEN root directory. Make sure you have not removed the RAVEN2.png file from your RAVEN installation.')
    end
end
end
