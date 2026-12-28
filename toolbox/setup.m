% Add the toolbox to the MATLAB path (bin is added last: the compiled MEX
% files in bin shadow the help-only stubs in lib).
root = fileparts( mfilename( 'fullpath' ) );
addpath( fullfile( root, 'lib' ) );
addpath( fullfile( root, 'bin' ) );
clear root;
