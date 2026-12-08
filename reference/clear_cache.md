# Clear the event cache

Event values read from FCS files are cached for the session so that
repeated plots and analyses don't re-read the files. The cache holds at
most `getOption("tidycyto.cache_mb", 2000)` megabytes; the oldest
entries are dropped first. `clear_cache()` empties it, for example after
an FCS file was replaced on disk with the same modification time.

## Usage

``` r
clear_cache()
```

## Value

`NULL`, invisibly.
