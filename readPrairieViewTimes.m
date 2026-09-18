function [relativeTime, absoluteTime] = readPrairieViewTimes(xmlFile)
% Return timestamps in seconds: planes x cycles, or 1 x frames for one cycle.
% Assumes ordered cycles and frames, with equal plane counts across cycles.

    xmlDocument = xmlread(char(xmlFile));
    sequences = xmlDocument.getElementsByTagName('Sequence');
    numberOfCycles = sequences.getLength();
    firstSequence = sequences.item(0);
    numberOfPlanes = firstSequence.getElementsByTagName('Frame').getLength();

    relativeTime = zeros(numberOfPlanes, numberOfCycles);
    absoluteTime = zeros(numberOfPlanes, numberOfCycles);

    for cycleIndex = 1:numberOfCycles
        sequence = sequences.item(cycleIndex - 1);
        frames = sequence.getElementsByTagName('Frame');

        for frameIndex = 1:numberOfPlanes
            frame = frames.item(frameIndex - 1);
            relativeTime(frameIndex, cycleIndex) = ...
                str2double(char(frame.getAttribute('relativeTime')));
            absoluteTime(frameIndex, cycleIndex) = ...
                str2double(char(frame.getAttribute('absoluteTime')));
        end
    end

    if numberOfCycles == 1
        relativeTime = relativeTime.';
        absoluteTime = absoluteTime.';
    end
end
