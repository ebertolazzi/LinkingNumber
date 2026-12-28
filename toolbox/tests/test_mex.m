function test_mex
%TEST_MEX  Self-checking tests of the MEX files lk and writhe.
%   Run from MATLAB after "setup" and building the MEX files:
%     cd toolbox; setup; addpath tests; test_mex

  A  = circle( 0, 0, 0, 1, 'xy', 60 );     % 3 x n, unit circle in the xy plane
  B  = circle( 1, 0, 0, 1, 'xz', 60 );     % Hopf partner of A
  C  = circle( 8, 0, 0, 1, 'xz', 60 );     % far away, unlinked

  % ---- linking number, both orientations of the input -----------------
  [L,E] = lk( A, B );
  assert( isequal( size(L), [2 2] ) && isequal( size(E), [2 2] ) );
  assert( isa( L, 'int64' ) && isa( E, 'double' ) );
  assert( abs( L(1,2) ) == 1, 'Hopf link must have |lk| = 1' );
  assert( L(1,2) == L(2,1) && all( diag(L) == 0 ) && all( diag(E) == 0 ) );
  assert( E(1,2) < 0.5 && E(1,2) == E(2,1), 'result must be certified' );

  [Lt,Et] = lk( A.', B.' );                % n x 3 input
  assert( isequal( L, Lt ) && isequal( E, Et ), 'n x 3 and 3 x n must agree' );

  L3 = lk( A, B, C );                      % three curves, one output
  assert( isequal( size(L3), [3 3] ) && L3(1,2) == L(1,2) );
  assert( L3(1,3) == 0 && L3(2,3) == 0 );

  lk( A, B );                              % nargout = 0 must work (ans)
  clear ans

  % 3 x 3 matrix: points are the columns
  T = [ 0 4 0; 0 0 4; 0 0 0 ];             % triangle in the xy plane
  assert( isequal( lk( T, T + [0;0;5] ), int64( [0 0; 0 0] ) ) );

  % duplicated closing point is dropped by default
  Ad = [ A, A(:,1) ];
  assert( isequal( lk( Ad, B ), L ) );
  assert( isequal( lk( Ad, B, 'DropClosing', true ), L ) );

  % ---- writhe -----------------------------------------------------------
  [W,EW] = writhe( A, B, C );
  assert( isequal( size(W), [3 1] ) && isequal( size(EW), [3 1] ), 'writhe returns n x 1' );
  assert( all( abs(W) <= EW + 1e-12 ), 'planar circles have null writhe' );
  [W1,EW1] = writhe( A.' );
  assert( isscalar( W1 ) && isscalar( EW1 ) );
  assert( W1 == W(1) );
  w0 = writhe( A );                        % one output
  assert( w0 == W(1) );

  K = trefoil( 400 );
  [Wk,Ek] = writhe( K );
  assert( Ek < 0.5 && abs( Wk ) > 1, 'trefoil has non trivial writhe' );

  % ---- error handling ---------------------------------------------------
  assertError( @() lk(),                          'LinkingNumber:lk:nargin' );
  assertError( @() lk( A ),                       'LinkingNumber:lk:nargin' );
  assertError( @() writhe(),                      'LinkingNumber:writhe:nargin' );
  assertError( @() writhe( 'DropClosing', true ), 'LinkingNumber:writhe:nargin' );
  assertError( @() lk2( A, B ),                   'LinkingNumber:lk:nargout' );
  assertError( @() lk( single(A), B ),            'LinkingNumber:lk:badInput' );
  assertError( @() lk( A+1i, B ),                 'LinkingNumber:lk:badInput' );
  assertError( @() lk( sparse(A), B ),            'LinkingNumber:lk:badInput' );
  assertError( @() lk( A, B(:,1:2) ),             'LinkingNumber:lk:badInput' );
  assertError( @() lk( A, ones(2,5) ),            'LinkingNumber:lk:badInput' );
  assertError( @() lk( A, cat(3,B,B) ),           'LinkingNumber:lk:badInput' );
  assertError( @() lk( A, B*NaN ),                'LinkingNumber:lk:badInput' );
  assertError( @() lk( A, B+Inf ),                'LinkingNumber:lk:badInput' );
  assertError( @() lk( A, {B} ),                  'LinkingNumber:lk:badInput' );
  assertError( @() lk( A, B, 'Bogus', 1 ),        'LinkingNumber:lk:badOption' );
  assertError( @() lk( A, B, 'DropClosing' ),     'LinkingNumber:lk:badOption' );
  assertError( @() lk( A, B, 'DropClosing', 'x'), 'LinkingNumber:lk:badOption' );
  assertError( @() writhe( ones(3,2) ),           'LinkingNumber:writhe:badInput' );
  % intersecting curves cannot be certified
  X = [ 0 2 2 0; 0 0 2 2; 0 0 0 0 ];
  Y = [ 1 1 1.5 1.5; 0 0 0 0; -1 1 1 -1 ];
  assertError( @() lk( X, Y ),                    'LinkingNumber:lk:computation' );

  fprintf( 1, 'test_mex: all checks passed\n' );
end

function varargout = lk2( varargin )
  [varargout{1:3}] = lk( varargin{:} );
end

function assertError( f, id )
  try
    f();
  catch ME
    assert( strcmp( ME.identifier, id ), ...
            'expected error id %s, got %s (%s)', id, ME.identifier, ME.message );
    return
  end
  error( 'expected error %s but no error was raised', id );
end

function P = circle( cx, cy, cz, r, plane, n )
  t = 2*pi*(0:n-1)/n;
  if strcmp( plane, 'xy' )
    P = [ cx+r*cos(t); cy+r*sin(t); cz+0*t ];
  else
    P = [ cx+r*cos(t); cy+0*t;      cz+r*sin(t) ];
  end
end

function P = trefoil( n )
  t = 2*pi*(0:n-1)/n;
  P = [ sin(t)+2*sin(2*t); cos(t)-2*cos(2*t); -sin(3*t) ];
end
