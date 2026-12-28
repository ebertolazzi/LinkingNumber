function varargout = lk( varargin )
%LK  Certified linking number of closed polygonal curves.
%
%   L = LK(P1,P2,...,Pn)
%   [L,ERR] = LK(P1,P2,...,Pn)
%   [___] = LK(___,'DropClosing',TF)
%
%   Each Pk describes a closed polygonal curve through its vertices. The
%   last vertex is joined to the first one, so a closed curve must NOT repeat
%   its first point (an exactly repeated closing point is dropped, see below).
%
%   Input
%     Pk   real, full, double matrix with the vertices of the k-th curve,
%          size 3-by-N (one point per column) or N-by-3 (one point per row),
%          with N >= 3 and finite entries. A 3-by-3 matrix is interpreted as
%          3-by-N, i.e. the points are the columns.
%     At least two curves are required.
%
%   Name-value options
%     'DropClosing'   logical, default true. If the last point of a curve is
%                     exactly equal to its first point it is removed, otherwise
%                     the zero-length closing segment would be ambiguous.
%
%   Output
%     L      n-by-n int64 matrix, L(i,j) = linking number of curve i with
%            curve j (symmetric, L(i,i) = 0).
%     ERR    n-by-n double matrix with the error bound of L(i,j).
%            L(i,j) is certified when ERR(i,j) < 0.5.
%
%   Errors (identifiers LinkingNumber:lk:*)
%     badInput, badOption, nargin, nargout, computation (curves intersect or
%     are too close to certify the result), outOfMemory.
%
%   Example
%     t = linspace(0,2*pi,100).'; t(end) = [];
%     A = [cos(t), sin(t), 0*t];            % unit circle in the xy plane
%     B = [1+cos(t), 0*t, sin(t)];          % circle in the xz plane, linked
%     L = lk(A,B)                           % L(1,2) = +-1
%
%   Reference
%     E. Bertolazzi, R. Ghiloni, R. Specogna, Efficient computation of
%     Linking number with certification, arXiv:1912.13121.
%
%   See also WRITHE.
  error( 'LinkingNumber:lk:notCompiled', ...
         'lk is not available: compile the MEX files (run CompileLK or ''rake mex'') and add toolbox/bin to the path (run setup).' );
end
