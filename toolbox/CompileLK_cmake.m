function CompileLK_cmake( varargin )
%COMPILELK_CMAKE  Build the MEX interfaces with CMake (target-based, parallel).
%
%   CompileLK_cmake
%
%   Configures the repository root with -DLK_BUILD_MATLAB=ON, builds in
%   <root>/build and writes lk/writhe into toolbox/bin. Equivalent to
%   "rake mex" from a shell. Requires CMake >= 3.21 and a C++20 compiler.

  root = fileparts( fileparts( mfilename( 'fullpath' ) ) );
  bdir = fullfile( root, 'build', 'matlab' );

  clear mex;
  if ismac
    setenv( 'PATH', [ getenv('PATH'), pathsep, '/usr/local/bin', pathsep, '/opt/homebrew/bin' ] );
  elseif ispc
    setenv( 'PATH', [ getenv('PATH'), pathsep, 'C:\Program Files\CMake\bin' ] );
  end

  cfg = sprintf( 'cmake -S "%s" -B "%s" -DCMAKE_BUILD_TYPE=Release -DLK_BUILD_MATLAB=ON -DLK_BUILD_TESTS=OFF -DMatlab_ROOT_DIR="%s"', ...
                 root, bdir, matlabroot );
  bld = sprintf( 'cmake --build "%s" --config Release --parallel', bdir );

  [st,out] = system( cfg ); disp( out );
  if st ~= 0, error( 'LinkingNumber:build', 'CMake configure failed' ); end
  [st,out] = system( bld ); disp( out );
  if st ~= 0, error( 'LinkingNumber:build', 'CMake build failed' ); end
end
