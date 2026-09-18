# FunctionJunction
A collection of useful MATLAB functions.

## Available functions

### `tc_lowpass`

Applies a first-order low-pass filter along any dimension of a floating-point array, preserving its shape.

```matlab
filtered = tc_lowpass(data, tau, dimension);

% Filter over time in an X-by-Y-by-Z-by-time array
filteredMovie = tc_lowpass(movie, 10, 4);
```

`tau` must be a scalar >= 1; larger values give stronger smoothing. If `dimension` is omitted, filtering uses the first nonsingleton dimension.

### `readPrairieViewTimes`

Extracts per-frame relative and absolute timestamps, in seconds, from PrairieView acquisition XML files.

```matlab
[relativeTime, absoluteTime] = readPrairieViewTimes('recording.xml');
```

For multiple cycles, each output is a planes-by-cycles matrix. For a single cycle, each output is a 1-by-N vector of frame timestamps. Assumes ordered cycles and frames, with equal plane counts across cycles. TIFF files are not required.

