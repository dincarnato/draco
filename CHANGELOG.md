# Changelog

## Unreleased (since 1.4.0)

Everything since the `v1.4.0` tag: the work on the GitHub master up to
d10c156 ("support forced win lengths through whitelist"), the fix of the
windows merger that followed it, and the fixes made on top of them.

### Breaking changes

Scripts that pass these options must be updated: an option that no longer
exists stops the program with an unknown-option error (exit status 2).

- **Removed**: `--softClusteringInits`, `--softClusteringIters` and
  `--softClusteringWeightModule`, the options of the former graph cut (see
  "New partitioning of the graph" below).
- **Renamed**: `--minWindowsOverlap` is now `--minWinOverlap`, with a new
  default (below). `--ignoreFirstEigengap` is replaced by
  `--evalFirstEigengap`, which has the opposite meaning (below).
- **`params` of the JSON output**: `"minWinOverlap"` and
  `"evalFirstEigengap"` replace the old keys; `softClusteringInits`,
  `softClusteringIters` and `softClusteringWeightModule` are gone;
  `softClusteringKmeansIters` and `distanceWarningThreshold` are new; and
  `winLen`, `winLenFracRnaLen` and `winOffset` are written as arrays
  (`"winLen":[100.000000]`).
- **Whitelist lines with a second field**: a line `ID X` now stops the
  program (exit status 1) unless X is a window length, an integer from 0 to
  65,535 (see "New"). In 1.4.0 such a line, for instance an ID followed by
  a description, did not match any transcript.
- **New checks of the window options at startup**: `--winLenFracRnaLen`
  outside (0, 1] is refused (1.4.0 capped values above 1 and ignored values
  of 0 or less; the message wrongly names `--minWindowBases`); several
  `--winOffset` values are refused unless there is one for each length;
  several `--winLen` values cannot be combined with `--winLenFracRnaLen`.
- **`--maxPermutations` must be greater than `--minPermutations`**; equal or
  lower values are refused at startup. The eigengaps are tested only from
  permutation `--minPermutations` on, so with such values none was ever
  tested.
- **`--minWinOverlap` must be between 0 and 1**; other values are refused.
- **The BED file of `--outputRawNClusters`** has new columns: the window
  length, after the end base, and one column with the number of clusters
  for each replicate (only the first replicate was written before). With
  several window lengths it has one block of rows for each length.
- **Building** needs the Boost.Thread library (compiled), not only the
  Boost headers.

### Changed defaults

These change the results of a run with default options.

- **The first eigengap is no longer tested.** It is taken as significant,
  so a window that is analysed has at least one conformation, and the search
  for more starts from the second eigengap. `--evalFirstEigengap` tests it
  against its null model, as 1.4.0 did by default.
- **`--eigengapAbsThresh` is 0.02** (was 0.03): the minimum difference
  between an eigengap and its null model.
- **`--minWinOverlap` is 0.2** of the window length (`--minWindowsOverlap`
  was 1). Windows with the same number of conformations that are separated
  by windows with a different number are merged into one region when they
  overlap by at least this much. With 1 this never happened.

The effect of the two eigengap defaults alone, everything else of this
release already in place, on the example files (one run each; the
permutations are not seeded): `1conf.mm` gives one region with one
conformation (none with the old defaults), `2confs.mm` is unchanged
(0.501/0.499), and `3confs.mm` gives two regions (0–299 with three
conformations, 181–295 with one) instead of seven.

### New

- **New partitioning of the graph.** The graph of each replicate is cut on
  its own: the eigenvectors of the graph are clustered with k-means and
  each base gets soft weights from its distance to the centres. With three
  or more conformations, `--softClusteringKmeansIters` (default 20)
  complete k-means runs are made, each started with k-means++, and the best
  is kept; with two, the weights come from the second eigenvector
  directly. The
  clusters of the replicates are then matched to each other (the
  permutation with the smallest distance) and averaged. A warning is
  logged when even the best match leaves a normalised distance of at least
  `--distanceWarningThreshold` (default 0.75). The iterative graph cut and
  its three options are gone.
- **Several window lengths.** `--winLen`, `--winLenFracRnaLen` and
  `--winOffset` accept several comma-separated values (one offset for all
  lengths, or one per length). Each length is analysed and one is kept for
  each transcript: every base takes the highest number of conformations of
  the windows covering it (0 when none could be analysed), and the length
  with the highest mean over the bases is kept. With `--maxIgnoreWins N`, a
  number counts only where at least N + 1 consecutive windows have it or a
  higher one. Ties go to the score without that requirement, then to the
  longest length, then to the largest offset. The JSON of a transcript
  gives the chosen `winLen` when several lengths were analysed, and its
  `winOffset` when the offsets differ between the lengths.
- **A window length for a transcript in the whitelist**: a length in bases
  (an integer) after the transcript ID, separated by a space, replaces
  `--winLen` for that transcript.
- **`heterogeneity` in `replicateClusters`**: for each window, the
  fraction of the replicates that found more than one conformation. A
  change of heterogeneity also starts a new `replicateClusters` entry, so
  there can be more entries than before.
- **Checks of the files on the command line**, before anything is read or
  written, with one message for each problem naming the file and its
  option (exit status 1):
  - `--mm` and `--whitelist` must exist and be readable; an MM file must be
    a regular, non-empty file.
  - `--output` and `--outputRawNClusters` must be writable, must not be a
    file that is read, and must not be the same file.
  - `--assignmentsDumpDir` and, with `--saveEigengapData`,
    `--eigengapDataOut` must be creatable and must not have the name of an
    output file. `--eigengapDataOut` is now created with its parents.

  Before, these errors gave an abort ("terminate called without an active
  exception"), "end-of-file magic marker not found" without a file name,
  an uncaught exception, or nothing at all: a missing whitelist was read as
  empty, and an unwritable `--outputRawNClusters` was skipped without a
  word.
- **README**: a section on the mutations that are used and on the file
  checks, and the new defaults.

### Changed

- **The A/C rule is applied when the MM file is loaded** (unless
  `--shape`): only the mutations on A/C bases are kept. The results do not
  change, because every step already removed the G/U mutations first. The
  MM files written with `--assignmentsDumpDir` now contain only A/C
  mutations.
- **Internal inconsistencies** (windows that differ between replicates)
  are reported with a message and exit status 1, instead of an uncaught
  exception.

### Fixed

- **Windows merger: duplicate and nested regions.** A region could be built
  from windows that were not consecutive: windows with one number of
  conformations, a few with another in between, then more with the first
  number. The windows after the gap that overlapped the windows before it
  by no more than the minimum overlap then started a second region with
  the same number of conformations, which ended at the same base and was
  nested in the first. The windows already merged are now skipped.
- **Windows merger: windows merged into a region they do not overlap
  enough.** A window with the same number of conformations that came after
  windows with a different number was merged into the region whatever its
  overlap with the last merged window: less than the minimum, none, or a
  gap. It is now merged only when it overlaps the last merged window by at
  least `--minWinOverlap` of the window length (rounded down to whole
  bases) and by at least one base.

  Neither merger defect could occur with the 1.4.0 default
  (`--minWindowsOverlap 1`), only with values below 1. They matter now
  that the default is 0.2. The unit tests of the master still expected
  the behaviour before this fix, so `test_draco` failed; they are updated,
  and a fuzz test of the merging was added.
- **Windows merger: blocks of windows joined where they barely overlap.**
  The weights of a region come from its windows, merged hierarchically: the
  two closest blocks of windows first, their clusters matched to each
  other, with coverage-weighted means. The distance between two blocks
  summed the dispersion of their windows' weights over every shared base,
  window and cluster, and added 0.25 for every base they do not share. A
  sum grows with the shared bases and with the windows of the blocks, so
  once the blocks held a few windows, joining two of them where they
  overlapped by two or three bases cost less than any large overlap, and
  their clusters were matched on those few bases. With noisy cuts that
  match could be wrong, and the windows of one block then entered the mean
  with the wrong labels, which blurred the weights of the region. The
  dispersion is now a mean over its terms, and the penalty for the bases
  that two blocks do not share is 0.5 per window length of such bases
  (instead of 0.25 per base, which, next to a mean, decided nearly every
  merge). Blocks that share few bases are still kept apart, but between
  pairs that differ by a few bases the dispersion decides: windows that
  agree are merged before a window that differs from them, whose labels are
  then matched against their consensus. On
  synthetic windows (400 bases, windows of 100 nt every base, three
  conformations) a transcript that had 7 of 301 windows with the wrong
  labels now has none, and its weights are practically those of a merge of
  the windows in order of position. A base filtered out of a window (no
  weights) now takes no part in the means and distances; it entered them
  with zero weights, which pulled the weights of the region towards zero
  there. This can change the weights of a region and the assignment of
  the reads.
- **Transcripts longer than 65,535 nt.** Window starts and region
  coordinates were 16-bit, so windows past base 65,535 wrapped around
  (base 66,000 became 464). Their regions were reported at wrong
  coordinates, out of order, or lost; with `--reportUninformative`, an
  uninformative window crossing base 65,535 stopped the program. The
  writer of the MM files of
  `--assignmentsDumpDir` also truncated the sequence length. All of these
  are 32-bit now.
- **Aborts and crashes in the count of conformations:**
  - with the first eigengap not tested (now the default; `--ignoreFirstEigengap`
    in 1.4.0) and only one useful eigengap (`--maxClusters 1`, or fewer
    than four eigengaps), the program aborted with "cannot find the number
    of clusters" and wrote files in /tmp. The window now gets one
    conformation.
  - with `--evalFirstEigengap --maxClusters 1` (the 1.4.0 default with
    `--maxClusters 1`) it crashed on some runs with
    `std::bad_optional_access`. The window now gets no conformation, as
    when no eigengap is significant.
- **A conformation to which no mutation is assigned** no longer stops the
  program ("contains only zeros. This should never happen"); the number of
  conformations of the region is lowered instead (the log says "a weights
  pattern is all zeros").
- **Reads that extend beyond a window** were judged on their part inside
  the window when deciding whether they are long enough for the
  assignment. They are now judged on their whole length, so reads at least
  one window long that only partly cover the window are used.
- **Output**:
  - a transcript still queued when the analysis ended could be left out of
    the JSON, and the end of the run could hang. This was not seen in a
    run, but the code allowed it.
  - the numbers of `replicateClusters` (confidence, heterogeneity) took
    the number format left on the output stream. They are now always
    written with three decimals.
- **MM files with an odd number of bases**: reading one wrote one
  character past the end of the sequence (out of bounds).
- **Files that were overwritten or aborted the program:**
  - `--output` or `--outputRawNClusters` naming an input file (an MM file
    or the whitelist) truncated it. It is now refused.
  - an MM file whose name has fewer than three characters made the program
    abort (`std::out_of_range`).
  - a dump of `--assignmentsDumpDir` (named
    `<transcript>_<start>-<end>.mm`) overwrote an input MM file with that
    name in that folder. Such a dump is now left out, with an error in the
    log.

### Performance

- The count of conformations (PTBA) and the cut of the windows run in
  parallel over the windows.
- The filtering of bases and reads in each window and the co-mutation
  matrices are computed once per transcript instead of in every pass of the
  reduction loop. The matrices are kept only for the windows that are cut.
  On two TERC CR4/5 amplicon replicates (defaults, one processor) a run
  took 1,517 s instead of 1,748 s, with the same regions. Peak memory is
  higher: 45 MB instead of 26 MB on a synthetic 1,500-nt transcript with
  `--shape --winLen 150 --winOffset 3`.

### Tests

- Unit tests for k-means and k-means++, pairwise distances, the matching of
  clusters across replicates and the new partitioning.
- The windows-merger tests follow the merger fix. A fuzz test of the
  merging of windows into regions covers a transcript longer than
  65,535 nt.
- New tests: the file checks (`test_input_files`), the count of
  conformations with `--maxClusters 1` (`test_ptba`), the A/C rule at load,
  the distance of the windows merger as a mean, the window-length score,
  the merging with the default overlap, the output writer and number
  format, and the reading of an odd-length MM file.
- The recorded merge that `test_windows_merger` replays (45 windows, four
  conformations) was regenerated for the mean distance by a Python
  reference of the merger (`test/windows_merger_reference.py`), which,
  with the former sum, reproduces every best pair and merged window of the
  former recording.
