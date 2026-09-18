function filtered = tc_lowpass(data, tau, dimension)
% Filter floating-point data along dimension, using tau >= 1 samples.
% Default: first nonsingleton dimension. Output shape is unchanged.

    if nargin < 3
        dimension = find(size(data) ~= 1, 1);
        if isempty(dimension)
            dimension = 1;
        end
    end

    filtered = data;
    indices = repmat({':'}, 1, max(ndims(data), dimension));
    for sampleIndex = 2:size(data, dimension)
        indices{dimension} = sampleIndex - 1;
        previous = filtered(indices{:});
        indices{dimension} = sampleIndex;
        filtered(indices{:}) = previous + ...
            (data(indices{:}) - previous) ./ tau;
    end
end
