function [idx, d] = elbowPoint(x, y)
%ELBOWPOINT Identify the elbow of a decreasing cost curve.
%
%   [IDX, D] = elbowPoint(X, Y)
%
%   X    - Independent variable (e.g., number of clusters)
%   Y    - Dependent variable (e.g., within-cluster scatter)
%   IDX  - Index of the elbow in the original input vectors
%   D    - Normalized perpendicular distance from the chord
%
%   Both axes are min-max normalized to [0,1]. The elbow is
%   identified as the interior point furthest below the chord
%   connecting the first and last points.
%
%   Intended for decreasing, convex cost curves.
%   Monotonicity and convexity are not explicitly enforced.
%
%   Returns NaN if:
%       - Fewer than three points are provided
%       - Either input contains NaN or Inf
%       - Either axis is constant
%       - Duplicate x-values are present
%       - No interior point lies meaningfully below the chord
%
%   D quantifies geometric elbow prominence, not statistical
%   confidence. The result depends on the evaluated range.

% Verify that the input variables are real numeric arrays
validateattributes(x, {'numeric'}, {'real'});
validateattributes(y, {'numeric'}, {'real'});
% Convert the independent variable into a column vector
x = double(x(:));
% Convert the dependent variable into a column vector
y = double(y(:));
% Verify that both input vectors contain the same number of points
assert(numel(x) == numel(y), ...
    'Input vectors must have the same number of elements.');
% Initialize the elbow index
idx = NaN;
% Initialize the elbow distance
d = NaN;
% Get the number of evaluated points
n = numel(x);
% Check whether sufficient points are available
if n < 3
    return;
end
% Check for nonfinite input values
if any(~isfinite(x)) || any(~isfinite(y))
    return;
end
% Sort the independent variable and retain the original indices
[x, ord] = sort(x, 'ascend');
% Reorder the dependent variable accordingly
y = y(ord);
% Check for duplicate independent-variable values
if any(diff(x) == 0)
    return;
end
% Calculate the range of the independent variable
rx = max(x) - min(x);
% Calculate the range of the dependent variable
ry = max(y) - min(y);
% Check for constant axes
if rx == 0 || ry == 0
    return;
end
% Min-max normalize the independent variable
xn = (x - min(x)) ./ rx;
% Min-max normalize the dependent variable
yn = (y - min(y)) ./ ry;
% Calculate the horizontal component of the endpoint chord
dx = xn(end) - xn(1);
% Calculate the vertical component of the endpoint chord
dy = yn(end) - yn(1);
% Calculate the Euclidean length of the endpoint chord
chordLength = hypot(dx, dy);
% Calculate signed perpendicular distances from the chord
dist = -(dx .* (yn - yn(1)) - ...
         dy .* (xn - xn(1))) ./ chordLength;
% Exclude the endpoints from elbow detection
dist([1, end]) = -Inf;
% Identify the largest perpendicular distance below the chord
[dmax, i] = max(dist);
% Define a numerical tolerance for negligible distances
tol = 32 * eps(1);
% Check whether a point lies meaningfully below the chord
if dmax > tol
    % Return the elbow index in the original input order
    idx = ord(i);
    % Return the normalized perpendicular distance
    d = dmax;
end
end % elbowPoint