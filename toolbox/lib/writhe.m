function varargout = writhe( varargin )
%WRITHE  Certified writhe of closed polygonal curves.
%
%   W = WRITHE(P1,P2,...,Pn)
%   [W,ERR] = WRITHE(P1,P2,...,Pn)
%   [___] = WRITHE(___,'DropClosing',TF)
%
%   Each Pk describes a closed polygonal curve through its vertices (the last
%   vertex is joined to the first one).
%
%   Input
%     Pk   real, full, double matrix with the vertices of the k-th curve,
%          size 3-by-N (one point per column) or N-by-3 (one point per row),
%          with N >= 3 and finite entries. A 3-by-3 matrix is interpreted as
%          3-by-N, i.e. the points are the columns.
%
%   Name-value options
%     'DropClosing'   logical, default true. If the last point of a curve is
%                     exactly equal to its first point it is removed.
%
%   Output
%     W      n-by-1 double vector, W(i) = writhe of curve i.
%     ERR    n-by-1 double vector with the error bound of W(i).
%
%   Errors (identifiers LinkingNumber:writhe:*)
%     badInput, badOption, nargin, nargout, computation, outOfMemory.
%
%   Example
%     t = linspace(0,2*pi,200).'; t(end) = [];
%     K = [sin(t)+2*sin(2*t), cos(t)-2*cos(2*t), -sin(3*t)];  % trefoil
%     [W,err] = writhe(K)
%
%   Reference
%     E. Bertolazzi, R. Ghiloni, R. Specogna, Efficient computation of
%     Linking number with certification, arXiv:1912.13121.
%
%   See also LK.
  error( 'LinkingNumber:writhe:notCompiled', ...
         'writhe is not available: compile the MEX files (run CompileLK or ''rake mex'') and add toolbox/bin to the path (run setup).' );
end
