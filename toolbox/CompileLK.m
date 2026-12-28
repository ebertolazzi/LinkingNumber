function CompileLK( varargin )
%COMPILELK  Build the MEX interfaces lk and writhe into toolbox/bin.
%
%   CompileLK            compile with the default C++ compiler
%   CompileLK('debug')   compile with debug information and no optimization
%
%   The sources need a C++20 compiler (Xcode Clang 15+, GCC 11+, MSVC 2019
%   16.11+) and are compiled against the interleaved complex API (-R2018a).
%   Use "mex -setup C++" to select the compiler.
%
%   An alternative build (CMake, multi-threaded, see README) is available
%   with CompileLK_cmake or, from a shell, with "rake mex".

  debug = nargin > 0 && strcmpi( varargin{1}, 'debug' );

  old_dir = cd( fileparts( mfilename( 'fullpath' ) ) );
  cleaner = onCleanup( @() cd( old_dir ) );

  if ~exist( 'bin', 'dir' ), mkdir( 'bin' ); end

  names   = { 'lk', 'writhe' };
  sources = { 'src/linking_number.cc' };

  if debug, opt = '-g -O0'; else, opt = '-O2'; end

  if ispc
    cxxflags = ['COMPFLAGS="$COMPFLAGS /std:c++20 /W3 /EHsc /fp:strict ', strrep(opt,'-O','/O'), '"'];
    if debug, cxxflags = strrep( cxxflags, '-g', '/Zi' ); end
  else
    cxxflags = ['CXXFLAGS="$CXXFLAGS -std=c++20 -Wall -Wextra -ffp-contract=off -fno-fast-math ', opt, '"'];
  end

  for k = 1:numel( names )
    name = names{k};
    fprintf( 1, '---------------------------------------------------------\n' );
    fprintf( 1, 'Compiling: %s\n', name );

    % a loaded (locked) MEX file cannot be overwritten
    while mislocked( name ), munlock( name ); end
    clear( name );

    args = [ { '-R2018a', '-Isrc', '-Isrc_mex', '-outdir', 'bin', '-output', name, cxxflags }, ...
             { [ 'src_mex/mex_', name, '.cc' ] }, sources ];
    if isunix && ~ismac
      % MATLAB ships an old libstdc++: link the compiler runtime statically
      args = [ args, { 'LDFLAGS="$LDFLAGS -static-libgcc -static-libstdc++"' } ];
    end
    fprintf( 1, 'mex %s\n', strjoin( args, ' ' ) );
    mex( args{:} );
  end

  fprintf( 1, '----------------------- DONE ----------------------------\n' );
end
