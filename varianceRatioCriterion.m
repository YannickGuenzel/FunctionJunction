function [vrc, info] = varianceRatioCriterion(X, labels)
%VARIANCERATIOCRITERION Calculate the Calinski-Harabasz index.
%
%   [VRC, INFO] = varianceRatioCriterion(X, LABELS)
%
%   X       - N-by-P data matrix (observations-by-features)
%   LABELS  - N-element vector of numeric cluster identities
%   VRC     - Calinski-Harabasz variance ratio criterion
%   INFO    - Structure containing supplementary statistics
%
%   VRC = (B / (k - 1)) / (W / (n - k))
%
%   B = between-cluster sum of squares
%   W = within-cluster sum of squares
%   k = number of clusters
%   n = number of observations
%
%   Larger values indicate better clustering solutions.
%   Returns NaN for undefined or degenerate clustering solutions.
%   Returns Inf for positive between-cluster scatter and zero
%   within-cluster scatter, provided 2 <= k < n.
%
%   Uses squared-Euclidean, centroid-based scatter.
%   Compatible with MATLAB R2016b and later.

% Validate the input data matrix
validateattributes(X, {'numeric'}, ...
    {'2d', 'real', 'finite', 'nonempty'});
% Convert the input data to double precision
X = double(X);
% Get the number of observations and features
[n, p] = size(X);
% Validate the cluster label vector
validateattributes(labels, {'numeric'}, ...
    {'vector', 'real', 'finite', 'numel', n});
% Renumber cluster identities consecutively from 1 to k
[~, ~, g] = unique(labels(:));
% Get the number of clusters
k = max(g);
% Calculate the number of observations per cluster
counts = accumarray(g, 1, [k, 1]);
% Translate the data to improve numerical stability
X = X - X(1, :);
% Preallocate the cluster-specific feature sums
S = zeros(k, p);
% Iterate over all features
for c = 1:p
    % Calculate the feature sum within each cluster
    S(:, c) = accumarray(g, X(:, c), [k, 1]);
end % c
% Calculate the cluster centroids
C = S ./ counts;
% Calculate the grand mean
gm = sum(S, 1) ./ n;
% Calculate the between-cluster sum of squares
B = sum(counts .* sum((C - gm).^2, 2));
% Calculate the within-cluster sum of squares
W = sum(sum((X - C(g, :)).^2));
% Calculate the total sum of squares
T = B + W;
% Initialize the variance ratio criterion
vrc = NaN;
% Store supplementary clustering statistics
info = struct( ...
    'k',       k, ...
    'n',       n, ...
    'between', B, ...
    'within',  W, ...
    'total',   T, ...
    'counts',  counts);
% Check for undefined or degenerate clustering solutions
if k < 2 || k >= n || T == 0
    return;
end
% Check for zero within-cluster scatter
if W == 0
    % Assign an infinite criterion to perfectly separated clusters
    vrc = Inf;
else
    % Calculate the Calinski-Harabasz variance ratio criterion
    vrc = (B / (k - 1)) / (W / (n - k));
end
end % varianceRatioCriterion