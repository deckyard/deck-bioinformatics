# SPDX-License-Identifier: LGPL-3.0-only
# SPDX-FileCopyrightText: Copyright (C) 2026 mplx <mplx@jennifer-lang.dev>
# pragma-jennifer-version: >=0.31.0

# bioinformatics - search: finding things inside a sequence.
# Spliced into bioinformatics.j via include - not a standalone module.
#
# Offsets are 0-based and half-open, in the coordinates of the sequence the
# caller passed in, including for reverse-strand features (mapped back, and
# tested directly).
#
# Matches overlap: `find("AAA", "AA")` reports two. That is why the IUPAC
# matcher walks the sequence itself instead of delegating to `regex`, whose
# scan is non-overlapping.
#
# Arguments are passed by value, so a helper cannot fill in a list handed to it.
# Every helper here returns what it found and the caller concatenates.
#
# Cost: an exact pattern (67 of the 76 recognition sequences) goes to
# `binary.indexOf`, 200 kb in well under a millisecond. A degenerate pattern is
# expanded into its concrete sequences, each searched natively (`CCWGG` is two
# scans); only one that expands past `MAX_SITE_EXPANSION` falls back to the
# interpreted scan, about 3 microseconds a position. Clean input passes
# validation in one native regex match; input that needs normalising costs an
# interpreted pass. A whole-table digest of 200 kb takes about 0.4 s.

/**
 * One place a pattern was found.
 *
 * @field start {int} 0-based offset of the first base, in the coordinates of
 *        the sequence searched
 * @field end {int} 0-based offset one past the last base
 * @field text {string} the matched subsequence, as it appears on `strand`
 * @field strand {int} +1 when found on the sequence given, -1 when found on its
 *        reverse complement
 * @field mismatches {int} how many positions differed, always 0 except for
 *        `findFuzzy`
 */
export def struct Match {
    start as int,
    end as int,
    text as string,
    strand as int,
    mismatches as int
};

# ------------------------------------------------------------- exact and fuzzy

/**
 * Find every occurrence of an exact subsequence.
 *
 * Overlapping occurrences are all reported. Only the strand given is searched;
 * reverse-complement the pattern to search the other. Works on protein too.
 *
 * @param s {string} the sequence to search
 * @param pattern {string} the subsequence to look for
 * @return {list of Match} every occurrence, in ascending order of `start`
 * @throws {Error} kind "bioinformatics" when either argument is empty or holds a
 *         non-residue, or the pattern is longer than the sequence
 * @example bioseq.find("AAA", "AA")   # two matches, at 0 and 1
 */
export func find(s as string, pattern as string) as list of Match {
    def subject as string init requireSequence($s);
    def needle as string init requireSequence($pattern);
    requireFits($subject, $needle);
    return scanExact(encoding.encode("utf-8", $subject), $needle, 1);
}

/**
 * Find every occurrence of an IUPAC pattern.
 *
 * The pattern may use ambiguity codes: `GGWCC` matches `GGACC` and `GGTCC`. The
 * relation is one-way: a pattern's `N` admits a subject's `A`, a pattern's `A`
 * does not admit a subject's `N`. `T` and `U` are the same base: both subject
 * and pattern are matched with `U` read as `T`, so an RNA pattern finds DNA and
 * the reverse. `Match.text` is the concrete subsequence found, spelled as in the
 * subject. Overlapping occurrences are all reported.
 *
 * @param s {string} the nucleotide sequence to search
 * @param pattern {string} the pattern, in IUPAC codes
 * @return {list of Match} every occurrence, in ascending order of `start`
 * @throws {Error} kind "bioinformatics" when either argument is empty or not a nucleic
 *         acid, or the pattern is longer than the sequence
 * @example bioseq.findIupac($dna, "GGWCC")
 * @example bioseq.findIupac("ACGU", "N")   # four matches
 */
export func findIupac(s as string, pattern as string) as list of Match {
    def subject as string init requireNucleotide($s);
    def needle as string init requireNucleotide($pattern);
    requireFits($subject, $needle);
    # U -> T keeps lengths and offsets, so the folded subject is searched and
    # only the reported text is taken back from the unfolded one
    def folded as string init strings.replace($subject, "U", "T");
    def hay as bytes init encoding.encode("utf-8", $folded);
    def hits as list of Match init matchIupac($hay, strings.replace($needle, "U", "T"), 1);
    if ($folded == $subject) {
        return $hits;
    }
    def original as bytes init encoding.encode("utf-8", $subject);
    def out as list of Match;
    for (def m in $hits) {
        $m.text = encoding.decode("utf-8", $original[$m.start..$m.end]);
        $out[] = $m;
    }
    return $out;
}

/**
 * The IUPAC scan, over already-validated sequences.
 *
 * An exact pattern is one `scanExact`. A degenerate one is expanded by
 * `expandSite` into its concrete sequences, each found by `scanExact`, and the
 * hits merged by `start`; two variants are distinct strings of one length, so no
 * offset is reported twice. Past `MAX_SITE_EXPANSION` variants it falls back to
 * `scanIupac`. Callers fold `U` to `T` first: the expansion is DNA-spelled.
 *
 * @param hay {bytes} a validated nucleotide sequence, `U` folded to `T`, as
 *        bytes so the many scans of one subject share one conversion
 * @param needle {string} a validated IUPAC pattern, `U` folded to `T`
 * @param strand {int} the strand label to stamp on each match
 * @return {list of Match} every occurrence, in ascending order of `start`
 * @internal
 */
func matchIupac(hay as bytes, needle as string, strand as int) {
    # Sixty-seven of the seventy-six recognition sequences are exact, so this is
    # the path a restriction map normally takes.
    if (isExactSite($needle)) {
        return scanExact($hay, $needle, $strand);
    }
    def variants as list of string init expandSite($needle, MAX_SITE_EXPANSION);
    if (len($variants) == 0) {
        return scanIupac($hay, $needle, $strand);
    }
    def all as list of Match;
    def runs as int init 0;
    for (def variant in $variants) {
        def hits as list of Match init scanExact($hay, $variant, $strand);
        if (len($hits) > 0) {
            $runs = $runs + 1;
        }
        for (def m in $hits) {
            $all[] = $m;
        }
    }
    if ($runs < 2) {
        return $all;
    }
    # starts are unique, so a native sort of the starts plus a start -> index
    # map orders the hits without an interpreted comparator
    def starts as list of int;
    def at as map of int to int;
    for (def i as int init 0; $i < len($all); $i = $i + 1) {
        $starts[] = $all[$i].start;
        $at[$all[$i].start] = $i;
    }
    def out as list of Match;
    for (def start in lists.sort($starts)) {
        $out[] = $all[$at[$start]];
    }
    return $out;
}

/**
 * The interpreted IUPAC scan, for a pattern too ambiguous to expand.
 *
 * Each pattern position is expanded once into the bases it admits, then the
 * subject is walked: O(n*m), about 3 microseconds a position.
 *
 * @param hay {bytes} a validated nucleotide sequence, `U` folded to `T`
 * @param needle {string} a validated IUPAC pattern, `U` folded to `T`
 * @param strand {int} the strand label to stamp on each match
 * @return {list of Match} every occurrence, in ascending order of `start`
 * @internal
 */
func scanIupac(hay as bytes, needle as string, strand as int) {
    def expansions as list of bytes;
    for (def code in strings.chars($needle)) {
        $expansions[] = encoding.encode("utf-8", expandIupac($code));
    }
    def m as int init len($needle);
    def anchor as int init anchorByte($expansions[0]);
    def last as int init len($hay) - $m;
    def out as list of Match;
    for (def i as int init 0; $i <= $last; $i = $i + 1) {
        # Reject on the first base with a single integer compare before paying
        # for a call. Nearly every pattern starts with an unambiguous base, so
        # this discards about three quarters of the offsets for the cost of one
        # comparison - and a call per offset is measurably the larger cost.
        if ($anchor >= 0 and $hay[$i] != $anchor) {
            continue;
        }
        if (iupacHitAt($hay, $i, $expansions, $m)) {
            $out[] = Match{
                start: $i,
                end: $i + $m,
                text: encoding.decode("utf-8", $hay[$i..$i + $m]),
                strand: $strand,
                mismatches: 0
            };
        }
    }
    return $out;
}

/**
 * Find every occurrence of an exact pattern, at native scan speed.
 *
 * The shared engine behind `find` and the exact half of `matchIupac`. Each
 * round searches the remaining suffix and the offset advances one past the hit,
 * so overlapping occurrences are all reported.
 *
 * @param hay {bytes} a validated sequence
 * @param needle {string} an exact pattern
 * @param strand {int} the strand label to stamp on each match
 * @return {list of Match} every occurrence
 * @internal
 */
func scanExact(hay as bytes, needle as string, strand as int) {
    def pin as bytes init encoding.encode("utf-8", $needle);
    def m as int init len($pin);
    def n as int init len($hay);
    def out as list of Match;
    def offset as int init 0;
    while ($offset + $m <= $n) {
        def start as int init binary.indexOf($hay, $pin, $offset);
        if ($start < 0) {
            break;
        }
        $out[] = Match{
            start: $start,
            end: $start + $m,
            text: encoding.decode("utf-8", $hay[$start..$start + $m]),
            strand: $strand,
            mismatches: 0
        };
        $offset = $start + 1;
    }
    return $out;
}

/**
 * Does the pattern match at this offset?
 *
 * @param hay {bytes} the subject
 * @param at {int} the offset to test
 * @param expansions {list of bytes} admitted bases, one entry per pattern position
 * @param m {int} the pattern length
 * @return {bool} true when every position is admitted
 * @internal
 */
func iupacHitAt(hay as bytes, at as int, expansions as list of bytes, m as int) {
    for (def j as int init 0; $j < $m; $j = $j + 1) {
        def allowed as bytes init $expansions[$j];
        def observed as int init $hay[$at + $j];
        def ok as bool init false;
        def choices as int init len($allowed);
        for (def k as int init 0; $k < $choices; $k = $k + 1) {
            if ($allowed[$k] == $observed) {
                $ok = true;
                break;
            }
        }
        if (not $ok) {
            return false;
        }
    }
    return true;
}

/**
 * Find every place a pattern occurs with at most a given number of mismatches.
 *
 * Substitutions only, no insertions or deletions. Each match carries its
 * `mismatches` count; matches come in ascending order of `start`, exact and
 * inexact together. Overlapping matches are all reported. Residues are compared
 * literally (no IUPAC). Use `editDistance` when indels matter.
 *
 * @param s {string} the sequence to search
 * @param pattern {string} the subsequence to look for
 * @param maxMismatches {int} how many differing positions to tolerate
 * @return {list of Match} every occurrence within the tolerance, by `start`
 * @throws {Error} kind "bioinformatics" when an argument is empty or holds a
 *         non-residue, the pattern is longer than the sequence, or the
 *         tolerance is negative
 * @example bioseq.findFuzzy($dna, "GAATTC", 1)
 */
export func findFuzzy(s as string, pattern as string, maxMismatches as int) as list of Match {
    def subject as string init requireSequence($s);
    def needle as string init requireSequence($pattern);
    requireFits($subject, $needle);
    if ($maxMismatches < 0) {
        raiseError("mismatch tolerance cannot be negative, got " +
            convert.toString($maxMismatches));
    }
    def hay as bytes init encoding.encode("utf-8", $subject);
    def pin as bytes init encoding.encode("utf-8", $needle);
    def m as int init len($pin);
    def last as int init len($hay) - $m;
    def out as list of Match;
    for (def i as int init 0; $i <= $last; $i = $i + 1) {
        def misses as int init countMismatches($hay, $i, $pin, $m, $maxMismatches);
        if ($misses <= $maxMismatches) {
            $out[] = Match{
                start: $i,
                end: $i + $m,
                text: encoding.decode("utf-8", $hay[$i..$i + $m]),
                strand: 1,
                mismatches: $misses
            };
        }
    }
    return $out;
}

/**
 * Count differing positions, giving up once the tolerance is exceeded.
 *
 * @param hay {bytes} the subject
 * @param at {int} the offset to compare from
 * @param pin {bytes} the pattern
 * @param m {int} the pattern length
 * @param limit {int} stop counting once this many mismatches are seen
 * @return {int} the mismatch count, or one past `limit` when it was exceeded
 * @internal
 */
func countMismatches(hay as bytes, at as int, pin as bytes, m as int, limit as int) {
    def misses as int init 0;
    for (def j as int init 0; $j < $m; $j = $j + 1) {
        if ($hay[$at + $j] != $pin[$j]) {
            $misses = $misses + 1;
            if ($misses > $limit) {
                return $misses;
            }
        }
    }
    return $misses;
}

/**
 * Reject a pattern longer than the sequence it is searched in.
 *
 * @param subject {string} the sequence
 * @param needle {string} the pattern
 * @throws {Error} kind "bioinformatics" when the pattern cannot fit
 * @internal
 */
func requireFits(subject as string, needle as string) {
    if (len($needle) > len($subject)) {
        raiseError("pattern is " + convert.toString(len($needle)) + " residues, longer than the " +
            convert.toString(len($subject)) + "-residue sequence");
    }
}

# ------------------------------------------------------------ open reading frames

/**
 * One open reading frame.
 *
 * @field frame {int} 1, 2 or 3 on the forward strand; -1, -2 or -3 on the reverse
 * @field strand {int} +1 or -1, the sign of `frame`
 * @field start {int} 0-based offset of the first base of the start codon, in
 *        the coordinates of the sequence searched
 * @field end {int} 0-based offset one past the last base, including the stop
 *        codon when there is one
 * @field length {int} bases spanned, `end` less `start`
 * @field nucleotides {string} the frame's sequence 5' to 3' as read, DNA-spelled,
 *        reverse-complemented for a reverse-strand frame
 * @field protein {string} the translation, without the trailing stop
 * @field stopped {bool} true when a stop codon ended the frame, false when it ran
 *        off the end of the sequence
 */
export def struct Orf {
    frame as int,
    strand as int,
    start as int,
    end as int,
    length as int,
    nucleotides as string,
    protein as string,
    stopped as bool
};

/**
 * Find open reading frames in all six frames, under the standard genetic code.
 *
 * @param nt {string} a DNA or RNA sequence
 * @param minAa {int} the shortest protein to report, in residues
 * @return {list of Orf} frames 1, 2, 3, then -1, -2, -3
 * @throws {Error} kind "bioinformatics" when the sequence is empty or not a nucleic
 *         acid, or `minAa` is negative
 */
export func orfs(nt as string, minAa as int) as list of Orf {
    return orfsWith($nt, $minAa, 1);
}

/**
 * Find open reading frames under a named genetic code.
 *
 * The code is an NCBI table id, not a codon map, because the search needs the
 * table's start codons: `BACTERIAL` (11) assigns codons as `STANDARD` (1) does
 * but has seven starts instead of three.
 *
 * Within a frame, an ORF begins at the first start codon and runs to the first
 * in-frame stop (an ambiguous codon that can only be a stop, such as `TAR`,
 * included); the next begins at the next start after that stop. ORFs never
 * overlap within a frame, and nested start codons are not reported separately.
 *
 * @param nt {string} a DNA or RNA sequence
 * @param minAa {int} the shortest protein to report, in residues
 * @param tableId {int} an NCBI genetic code id
 * @return {list of Orf} frames 1, 2, 3, then -1, -2, -3
 * @throws {Error} kind "bioinformatics" when the sequence is empty or not a nucleic
 *         acid, `minAa` is negative, or the table id is unknown
 * @example bioseq.orfsWith($genome, 50, 11)   # bacterial starts
 */
export func orfsWith(nt as string, minAa as int, tableId as int) as list of Orf {
    def clean as string init requireNucleotide($nt);
    if ($minAa < 0) {
        raiseError("minimum ORF length cannot be negative, got " + convert.toString($minAa));
    }
    def table as map of string to string init codonTable($tableId);
    def starts as list of string init startCodons($tableId);
    def startSet as map of string to bool;
    for (def codon in $starts) {
        $startSet[$codon] = true;
    }
    def forward as string init strings.replace($clean, "U", "T");
    def reverse as string init reverseComplement($forward);
    def out as list of Orf;
    for (def f as int init 1; $f <= 3; $f = $f + 1) {
        for (def o in collectOrfs($forward, $f, $f, $startSet, $table, $minAa)) {
            $out[] = $o;
        }
    }
    for (def f as int init 1; $f <= 3; $f = $f + 1) {
        for (def o in collectOrfs($reverse, $f, -$f, $startSet, $table, $minAa)) {
            $out[] = $o;
        }
    }
    return $out;
}

/**
 * Scan one reading frame of one strand, appending what it finds.
 *
 * `strandSequence` is already oriented 5' to 3' for the strand in question, so
 * the scan is identical either way; only the final coordinate mapping differs.
 *
 * @param strandSequence {string} the strand, oriented for reading
 * @param offset {int} 1, 2 or 3 - how many bases to skip
 * @param frame {int} the frame number to record, signed
 * @param startSet {map of string to bool} the table's start codons
 * @param table {map of string to string} the genetic code
 * @param minAa {int} the shortest protein to report
 * @return {list of Orf} what this frame yielded
 * @internal
 */
func collectOrfs(
    strandSequence as string,
    offset as int,
    frame as int,
    startSet as map of string to bool,
    table as map of string to string,
    minAa as int) {
    def out as list of Orf;
    def strandBytes as bytes init encoding.encode("utf-8", $strandSequence);
    def n as int init len($strandBytes);
    def openAt as int init -1;
    # each codon met, and whether it is a stop: resolving an ambiguous one is
    # slow, and a run of N repeats it
    def stops as map of string to bool;
    def i as int init $offset - 1;
    while ($i + 3 <= $n) {
        # cut the codon from the byte buffer: a string slice is rune-indexed and
        # would cost O(i), turning the frame scan quadratic
        def kb as bytes;
        $kb[] = $strandBytes[$i];
        $kb[] = $strandBytes[$i + 1];
        $kb[] = $strandBytes[$i + 2];
        def codon as string init encoding.decode("utf-8", $kb);
        if ($openAt < 0) {
            if (maps.has($startSet, $codon)) {
                $openAt = $i;
            }
            $i = $i + 3;
            continue;
        }
        if (not maps.has($stops, $codon)) {
            $stops[$codon] = isStop($codon, $table);
        }
        if ($stops[$codon]) {
            for (def o in recordOrf($strandBytes, $openAt, $i + 3, $frame, $table, $minAa, true)) {
                $out[] = $o;
            }
            $openAt = -1;
        }
        $i = $i + 3;
    }
    # a frame that runs off the end without a stop is still worth reporting: on
    # a fragment it usually means the gene continues past the sequence you have
    if ($openAt >= 0) {
        def last as int init $openAt + ($n - $openAt) // 3 * 3;
        for (def o in recordOrf($strandBytes, $openAt, $last, $frame, $table, $minAa, false)) {
            $out[] = $o;
        }
    }
    return $out;
}

/**
 * Does `translate` read this codon as a stop? An ambiguous one does when every
 * codon it admits is a stop (`TAR`, `TRA`).
 *
 * @param codon {string} a three-character codon, DNA-spelled
 * @param table {map of string to string} the genetic code
 * @return {bool} true for a stop
 * @internal
 */
func isStop(codon as string, table as map of string to string) {
    if (maps.has($table, $codon)) {
        return $table[$codon] == "*";
    }
    return resolveAmbiguous($codon, $table) == "*";
}

/**
 * Build one `Orf`, mapping reverse-strand coordinates back to the original.
 *
 * The length filter runs on the codon count before anything is sliced or
 * translated, so frames shorter than `minAa` cost nothing.
 *
 * @param strandBytes {bytes} the strand as read
 * @param from {int} start offset within `strandBytes`
 * @param upto {int} end offset within `strandBytes`, half-open
 * @param frame {int} the signed frame number
 * @param table {map of string to string} the genetic code
 * @param minAa {int} the shortest protein to report
 * @param stopped {bool} whether a stop codon closed the frame
 * @return {list of Orf} one record, or none when the ORF was filtered out
 * @internal
 */
func recordOrf(
    strandBytes as bytes,
    from as int,
    upto as int,
    frame as int,
    table as map of string to string,
    minAa as int,
    stopped as bool) {
    def out as list of Orf;
    def codons as int init ($upto - $from) // 3;
    if ($codons < 1) {
        return $out;
    }
    # the protein is one residue per codon, less the stop
    def residues as int init $codons;
    if ($stopped) {
        $residues = $codons - 1;
    }
    if ($residues < $minAa) {
        return $out;
    }
    def nucleotides as string init encoding.decode("utf-8", $strandBytes[$from..$upto]);
    def protein as string init translateClean($nucleotides, $table);
    if ($stopped and len($protein) > 0) {
        $protein = $protein[0..len($protein) - 1];
    }
    def strand as int init 1;
    def start as int init $from;
    def finish as int init $upto;
    if ($frame < 0) {
        # a position p on the reverse complement of an n-base sequence is
        # position n-1-p on the original, so the half-open span [from, to)
        # becomes [n-to, n-from)
        $strand = -1;
        def n as int init len($strandBytes);
        $start = $n - $upto;
        $finish = $n - $from;
    }
    $out[] = Orf{
        frame: $frame,
        strand: $strand,
        start: $start,
        end: $finish,
        length: $upto - $from,
        nucleotides: $nucleotides,
        protein: $protein,
        stopped: $stopped
    };
    return $out;
}

# ------------------------------------------------------------------ CpG islands

/**
 * A stretch of sequence singled out by a scan.
 *
 * @field start {int} 0-based offset of the first base
 * @field end {int} 0-based offset one past the last base
 * @field length {int} bases spanned
 * @field gc {float} GC percentage across the region
 * @field obsExp {float} observed CpG dinucleotides over the number expected
 *        from the region's C and G counts
 */
export def struct Region {
    start as int,
    end as int,
    length as int,
    gc as float,
    obsExp as float
};

/**
 * Find CpG islands by the Gardiner-Garden and Frommer criteria.
 *
 * A window qualifies when its GC percentage is at least `minGc` and its observed
 * over expected CpG is at least `minObsExp`, expected being
 * `(C count * G count) / length`. The classic values are 200, 50.0 and 0.6.
 * Qualifying windows that touch or overlap are merged, and `gc` and `obsExp`
 * are recomputed over each merged region. A sequence shorter than one window
 * gives an empty list.
 *
 * The tests are exact: each threshold is taken at its shortest decimal form
 * (`0.65` is 65/100) and compared against integer counts, so a window whose
 * ratio equals the threshold qualifies. The reported `gc` and `obsExp` are
 * floats.
 *
 * @param s {string} a DNA sequence
 * @param window {int} the scanning window in bases; must be positive
 * @param minGc {float} the minimum GC percentage, 0 to 100
 * @param minObsExp {float} the minimum observed-over-expected CpG ratio
 * @return {list of Region} the islands, in ascending order of `start`
 * @throws {Error} kind "bioinformatics" when the sequence is empty or not DNA, or a
 *         parameter is out of range
 * @see Gardiner-Garden M, Frommer M (1987) J Mol Biol 196:261-282
 * @example bioseq.cpgIslands($promoter, 200, 50.0, 0.6)
 */
export func cpgIslands(
    s as string,
    window as int,
    minGc as float,
    minObsExp as float) as list of Region {
    def clean as string init requireDna($s);
    if ($window <= 0) {
        raiseError("window must be positive, got " + convert.toString($window));
    }
    if ($minGc < 0.0 or $minGc > 100.0) {
        raiseError("minimum GC must be a percentage between 0 and 100");
    }
    if ($minObsExp < 0.0) {
        raiseError("minimum observed/expected ratio cannot be negative");
    }
    def n as int init len($clean);
    def out as list of Region;
    if ($n < $window) {
        return $out;
    }
    def buf as bytes init encoding.encode("utf-8", $clean);

    # Thresholds as exact fractions: the float division this replaced rounded
    # twice and rejected a window at exactly 0.65. Integer cross-multiplication
    # is used when every product fits an int, decimal arithmetic otherwise.
    def gcExact as decimal.Decimal init decimal.from($minGc);
    def oeExact as decimal.Decimal init decimal.from($minObsExp);
    def gcParts as list of int init exactFraction($gcExact);
    def oeParts as list of int init exactFraction($oeExact);
    def integral as bool init productsFit($gcParts, $oeParts, $window);

    # prefix sums, so each window's counts are read in constant time rather than
    # recounted - the difference between a linear scan and a quadratic one
    def cAt as list of int;
    def gAt as list of int;
    def cgAt as list of int;
    $cAt[] = 0;
    $gAt[] = 0;
    $cgAt[] = 0;
    for (def i as int init 0; $i < $n; $i = $i + 1) {
        def isC as int init 0;
        def isG as int init 0;
        if ($buf[$i] == 67) {
            $isC = 1;
        }
        if ($buf[$i] == 71) {
            $isG = 1;
        }
        def isCg as int init 0;
        if ($i > 0 and $buf[$i - 1] == 67 and $buf[$i] == 71) {
            $isCg = 1;
        }
        $cAt[] = $cAt[$i] + $isC;
        $gAt[] = $gAt[$i] + $isG;
        $cgAt[] = $cgAt[$i] + $isCg;
    }

    # collect qualifying windows as a merged span, then describe each span once
    def spanStart as int init -1;
    def spanEnd as int init -1;
    for (def start as int init 0; $start + $window <= $n; $start = $start + 1) {
        def finish as int init $start + $window;
        def qualifies as bool init false;
        if ($integral) {
            $qualifies = windowQualifies($cAt, $gAt, $cgAt, $start, $finish, $gcParts, $oeParts);
        } else {
            $qualifies = windowQualifiesDecimal(
                $cAt,
                $gAt,
                $cgAt,
                $start,
                $finish,
                $gcExact,
                $oeExact);
        }
        if ($qualifies) {
            if ($spanStart < 0) {
                $spanStart = $start;
                $spanEnd = $finish;
            } elseif ($start <= $spanEnd) {
                $spanEnd = $finish;
            } else {
                $out[] = describeRegion($cAt, $gAt, $cgAt, $spanStart, $spanEnd);
                $spanStart = $start;
                $spanEnd = $finish;
            }
        }
    }
    if ($spanStart >= 0) {
        $out[] = describeRegion($cAt, $gAt, $cgAt, $spanStart, $spanEnd);
    }
    return $out;
}

/**
 * A non-negative decimal as an int fraction `[numerator, denominator]`.
 *
 * @param d {decimal.Decimal} the value
 * @return {list of int} `[num, 10^scale]`, or empty when the scale exceeds 9 or
 *         the value is 10^9 or more, so neither part passes 10^18
 * @internal
 */
func exactFraction(d as decimal.Decimal) {
    def out as list of int;
    def scale as int init decimal.scale($d);
    if ($scale > 9 or decimal.compare($d, 1000000000) >= 0) {
        return $out;
    }
    def den as decimal.Decimal init decimal.pow(10, $scale);
    $out[] = decimal.toInt(decimal.mul($d, $den));
    $out[] = decimal.toInt($den);
    return $out;
}

/**
 * Do the integer window tests stay inside an int for these thresholds?
 *
 * Every product in `windowQualifies` is at most a fraction part times
 * `window * window` (`100 * den` for the GC test).
 *
 * @param gc {list of int} the GC threshold as `[num, den]`, or empty
 * @param oe {list of int} the obs/exp threshold as `[num, den]`, or empty
 * @param window {int} the window width
 * @return {bool} true when the integer path is safe
 * @internal
 */
func productsFit(gc as list of int, oe as list of int, window as int) {
    if (len($gc) != 2 or len($oe) != 2 or $window > 3037000499) {
        return false;
    }
    def widest as int init 100 * $gc[1];
    for (def part in [$gc[0], $oe[0], $oe[1]]) {
        if ($part > $widest) {
            $widest = $part;
        }
    }
    return $widest <= 9223372036854775807 // ($window * $window);
}

/**
 * Does the half-open window meet both thresholds? Integer arithmetic.
 *
 * The caller has checked that every product below fits an int.
 *
 * @param cAt {list of int} prefix sums of C
 * @param gAt {list of int} prefix sums of G
 * @param cgAt {list of int} prefix sums of the CG dinucleotide
 * @param from {int} window start
 * @param upto {int} window end, half-open
 * @param gc {list of int} minimum GC percentage as `[num, den]`
 * @param oe {list of int} minimum observed/expected ratio as `[num, den]`
 * @return {bool} true when the window qualifies
 * @internal
 */
func windowQualifies(
    cAt as list of int,
    gAt as list of int,
    cgAt as list of int,
    from as int,
    upto as int,
    gc as list of int,
    oe as list of int) {
    def width as int init $upto - $from;
    def c as int init $cAt[$upto] - $cAt[$from];
    def g as int init $gAt[$upto] - $gAt[$from];
    # 100 (c + g) / width >= num / den
    if (100 * ($c + $g) * $gc[1] < $gc[0] * $width) {
        return false;
    }
    if ($c == 0 or $g == 0) {
        return false;
    }
    # a CG straddling the window's left edge belongs to the previous window
    def observed as int init $cgAt[$upto] - $cgAt[$from + 1];
    # observed / (c g / width) >= num / den
    return $observed * $width * $oe[1] >= $oe[0] * $c * $g;
}

/**
 * Does the half-open window meet both thresholds? Decimal arithmetic, for
 * thresholds or windows whose integer products could overflow.
 *
 * @param cAt {list of int} prefix sums of C
 * @param gAt {list of int} prefix sums of G
 * @param cgAt {list of int} prefix sums of the CG dinucleotide
 * @param from {int} window start
 * @param upto {int} window end, half-open
 * @param minGc {decimal.Decimal} minimum GC percentage
 * @param minObsExp {decimal.Decimal} minimum observed/expected ratio
 * @return {bool} true when the window qualifies
 * @internal
 */
func windowQualifiesDecimal(
    cAt as list of int,
    gAt as list of int,
    cgAt as list of int,
    from as int,
    upto as int,
    minGc as decimal.Decimal,
    minObsExp as decimal.Decimal) {
    def width as int init $upto - $from;
    def c as int init $cAt[$upto] - $cAt[$from];
    def g as int init $gAt[$upto] - $gAt[$from];
    if (decimal.compare(decimal.mul(100, $c + $g), decimal.mul($minGc, $width)) < 0) {
        return false;
    }
    if ($c == 0 or $g == 0) {
        return false;
    }
    def observed as int init $cgAt[$upto] - $cgAt[$from + 1];
    return decimal.compare(
        decimal.mul($observed, $width),
        decimal.mul(decimal.mul($c, $g), $minObsExp)) >= 0;
}

/**
 * Describe a merged span as a `Region`.
 *
 * @param cAt {list of int} prefix sums of C
 * @param gAt {list of int} prefix sums of G
 * @param cgAt {list of int} prefix sums of the CG dinucleotide
 * @param from {int} region start
 * @param upto {int} region end, half-open
 * @return {Region} the described region
 * @internal
 */
func describeRegion(
    cAt as list of int,
    gAt as list of int,
    cgAt as list of int,
    from as int,
    upto as int) {
    def width as int init $upto - $from;
    def c as int init $cAt[$upto] - $cAt[$from];
    def g as int init $gAt[$upto] - $gAt[$from];
    def observed as int init $cgAt[$upto] - $cgAt[$from + 1];
    def ratio as float init 0.0;
    if ($c > 0 and $g > 0) {
        # one division of exact integers, so the ratio is rounded once
        $ratio = 1.0 * $observed * $width / ($c * $g);
    }
    return Region{
        start: $from,
        end: $upto,
        length: $width,
        gc: 100.0 * ($c + $g) / $width,
        obsExp: $ratio
    };
}

# ------------------------------------------------------------ restriction sites

/**
 * One place an enzyme recognises.
 *
 * @field enzyme {string} the enzyme's name
 * @field start {int} 0-based offset of the first base of the recognition site
 * @field end {int} 0-based offset one past the site
 * @field cut {int} 0-based offset at which the top strand is cut
 * @field site {string} the sequence found, which for a degenerate
 *        recognition sequence is the concrete match rather than the pattern
 * @field strand {int} +1, or -1 for a site found only on the reverse strand
 */
export def struct Site {
    enzyme as string,
    start as int,
    end as int,
    cut as int,
    site as string,
    strand as int
};

/**
 * How `restrictionSites`, `enzymesCutting` and `nonCutters` read a sequence.
 *
 * @field circular {bool} true for a closed circle, such as a plasmid; false (the
 *        default) for a linear molecule
 */
export def struct SearchOptions {
    circular as bool
};

/**
 * Find where the named enzymes cut a sequence.
 *
 * Every recognition sequence in the table is palindromic, so one forward scan
 * finds every site. A non-palindromic site would also be searched on the reverse
 * strand and reported with `strand: -1`. With `opts.circular` a site spanning the
 * origin is listed too: its `end` is not greater than its `start`, and `cut`
 * is always an offset into the sequence. A name given more than once (in any
 * case) is searched once.
 *
 * @param s {string} a DNA sequence
 * @param names {list of string} enzyme names, any case
 * @param opts? {SearchOptions} `circular` for a closed circle; left out, linear
 * @return {list of Site} every site, ordered by `cut`, then enzyme name
 * @throws {Error} kind "bioinformatics" when the sequence is empty or not DNA, or an
 *         enzyme is not in the table
 * @example
 *   def o as bioseq.SearchOptions init bioseq.SearchOptions{circular: true};
 *   bioseq.restrictionSites($plasmid, ["EcoRI", "BamHI"], $o)
 */
export func restrictionSites(
    s as string,
    names as list of string,
    opts? as SearchOptions) as list of Site {
    def clean as string init requireDna($s);
    def found as list of Site;
    if ($opts.circular) {
        for (def e in namedEnzymes($names)) {
            for (def site in circularSites($clean, $e)) {
                $found[] = wrapSite($site, len($clean));
            }
        }
        return sortSites($found);
    }
    def hay as bytes init encoding.encode("utf-8", $clean);
    for (def e in namedEnzymes($names)) {
        for (def site in enzymeSites($hay, $e)) {
            $found[] = $site;
        }
    }
    return sortSites($found);
}

/**
 * The enzymes of a list of names, each once.
 *
 * @param names {list of string} enzyme names, any case
 * @return {list of Enzyme} the enzymes, in the order first named
 * @throws {Error} kind "bioinformatics" when a name is not in the table
 * @internal
 */
func namedEnzymes(names as list of string) {
    def out as list of Enzyme;
    def asked as map of string to bool;
    for (def name in $names) {
        def e as Enzyme init enzyme($name);
        if (not maps.has($asked, $e.name)) {
            $asked[$e.name] = true;
            $out[] = $e;
        }
    }
    return $out;
}

/**
 * Every site of one enzyme on a circular sequence, those spanning the origin
 * included, unordered.
 *
 * The start of the sequence is repeated after its end, one base short of the
 * site, so each site is found once, at the offset it starts at. A site longer
 * than the circle does not fit on it.
 *
 * @param clean {string} a validated DNA sequence
 * @param e {Enzyme} the enzyme
 * @return {list of Site} the sites; `end` and `cut` are past the sequence's
 *         length for a site that runs through the origin
 * @internal
 */
func circularSites(clean as string, e as Enzyme) {
    if (len($e.site) > len($clean)) {
        def none as list of Site;
        return $none;
    }
    return enzymeSites(encoding.encode("utf-8", $clean + $clean[..len($e.site) - 1]), $e);
}

/**
 * A site of `circularSites` with its offsets inside the sequence.
 *
 * @param site {Site} the site
 * @param n {int} the length of the circle
 * @return {Site} the site; `end` stays `n` for one that ends at the origin
 * @internal
 */
func wrapSite(site as Site, n as int) {
    def out as Site init $site;
    if ($out.end > $n) {
        $out.end = $out.end - $n;
    }
    $out.cut = $out.cut % $n;
    return $out;
}

/**
 * Every site of one enzyme, both strands, unordered.
 *
 * @param hay {bytes} a validated DNA sequence
 * @param e {Enzyme} the enzyme
 * @return {list of Site} forward hits, then reverse-strand hits of a
 *         non-palindromic site
 * @internal
 */
func enzymeSites(hay as bytes, e as Enzyme) {
    def out as list of Site;
    if (len($e.site) > len($hay)) {
        return $out;
    }
    for (def m in matchIupac($hay, $e.site, 1)) {
        $out[] = siteFrom($e, $m);
    }
    def flipped as string init reverseComplement($e.site);
    if ($flipped != $e.site) {
        for (def m in matchIupac($hay, $flipped, -1)) {
            $out[] = siteFrom($e, $m);
        }
    }
    return $out;
}

/**
 * Build a `Site` from an enzyme and the match that located it.
 *
 * On the forward strand the top strand is cut `cutTop` into the site. A
 * reverse-strand hit is the site read on the bottom strand, so its cut on the
 * forward strand is the enzyme's bottom-strand cut mirrored: `end - cutBottom`.
 * For a palindromic site, where `cutBottom == len(site) - cutTop`, both agree.
 *
 * @param e {Enzyme} the enzyme
 * @param m {Match} where its recognition sequence was found
 * @return {Site} the site record
 * @internal
 */
func siteFrom(e as Enzyme, m as Match) {
    def cut as int init $m.start + $e.cutTop;
    if ($m.strand < 0) {
        $cut = $m.end - $e.cutBottom;
    }
    return Site{
        enzyme: $e.name,
        start: $m.start,
        end: $m.end,
        cut: $cut,
        site: $m.text,
        strand: $m.strand
    };
}

/**
 * Order sites by cut position, then by enzyme name; stable.
 *
 * Each site becomes one int key, `(cut * names + nameRank) * count + index`, and
 * the keys go through the native `lists.sort`: a 200 kb digest with the whole
 * table (about 10 000 sites) went from about a second in `mergeSortSites` to
 * under a tenth. The index in the low digits keeps equal sites in input order
 * and recovers the site. When a key could overflow an int it falls back to
 * `mergeSortSites`.
 *
 * @param sites {list of Site} the sites to order
 * @return {list of Site} the same sites, ordered
 * @internal
 */
func sortSites(sites as list of Site) {
    def count as int init len($sites);
    if ($count < 2) {
        return $sites;
    }
    def seen as map of string to bool;
    def names as list of string;
    def maxCut as int init 0;
    for (def site in $sites) {
        if (not maps.has($seen, $site.enzyme)) {
            $seen[$site.enzyme] = true;
            $names[] = $site.enzyme;
        }
        if ($site.cut > $maxCut) {
            $maxCut = $site.cut;
        }
    }
    def width as int init len($names);
    # every key is below (maxCut + 1) * width * count
    if ($maxCut + 1 > 9223372036854775807 // ($width * $count)) {
        return mergeSortSites($sites);
    }
    def rank as map of string to int;
    def r as int init 0;
    for (def name in lists.sort($names)) {
        $rank[$name] = $r;
        $r = $r + 1;
    }
    def keys as list of int;
    for (def i as int init 0; $i < $count; $i = $i + 1) {
        $keys[] = ($sites[$i].cut * $width + $rank[$sites[$i].enzyme]) * $count + $i;
    }
    def out as list of Site;
    for (def key in lists.sort($keys)) {
        $out[] = $sites[$key % $count];
    }
    return $out;
}

/**
 * Merge sort over sites, so ordering stays O(n log n) in the number of sites.
 *
 * A digest of a long sequence with the whole enzyme table produces thousands of
 * sites; the quadratic insertion sort this replaced dominated the digest.
 *
 * @param sites {list of Site} the sites to order
 * @return {list of Site} the same sites, ordered
 * @internal
 */
func mergeSortSites(sites as list of Site) {
    def total as int init len($sites);
    if ($total < 2) {
        return $sites;
    }
    def middle as int init $total // 2;
    def left as list of Site;
    def right as list of Site;
    for (def i as int init 0; $i < $middle; $i = $i + 1) {
        $left[] = $sites[$i];
    }
    for (def i as int init $middle; $i < $total; $i = $i + 1) {
        $right[] = $sites[$i];
    }
    return mergeSiteRuns(mergeSortSites($left), mergeSortSites($right));
}

/**
 * Merge two ordered runs of sites into one.
 *
 * @param left {list of Site} an ordered run
 * @param right {list of Site} another ordered run
 * @return {list of Site} the merged run
 * @internal
 */
func mergeSiteRuns(left as list of Site, right as list of Site) {
    def out as list of Site;
    def i as int init 0;
    def j as int init 0;
    while ($i < len($left) and $j < len($right)) {
        if (sitePrecedes($right[$j], $left[$i])) {
            $out[] = $right[$j];
            $j = $j + 1;
        } else {
            $out[] = $left[$i];
            $i = $i + 1;
        }
    }
    while ($i < len($left)) {
        $out[] = $left[$i];
        $i = $i + 1;
    }
    while ($j < len($right)) {
        $out[] = $right[$j];
        $j = $j + 1;
    }
    return $out;
}

/**
 * Does one site sort before another?
 *
 * By cut position, then by enzyme name so the order is total and the output is
 * reproducible whatever order the enzymes were asked for in.
 *
 * @param a {Site} the site being placed
 * @param b {Site} the site already in the list
 * @return {bool} true when `a` belongs before `b`
 * @internal
 */
func sitePrecedes(a as Site, b as Site) {
    if ($a.cut != $b.cut) {
        return $a.cut < $b.cut;
    }
    return $a.enzyme < $b.enzyme;
}

/**
 * The enzymes in the table that have at least one site in the sequence.
 *
 * Faster than `restrictionSites` over the whole table: it stops at the first
 * site of each enzyme.
 *
 * @param s {string} a DNA sequence
 * @param opts? {SearchOptions} `circular` counts a site spanning the origin; left out, linear
 * @return {list of string} enzyme names, alphabetical
 * @throws {Error} kind "bioinformatics" when the sequence is empty or not DNA
 */
export func enzymesCutting(s as string, opts? as SearchOptions) as list of string {
    def clean as string init requireDna($s);
    def text as string init $clean;
    if ($opts.circular) {
        # the start again after the end, as far as the longest site reaches
        $text = $clean + $clean[..math.min(longestSite() - 1, len($clean))];
    }
    def buf as bytes init encoding.encode("utf-8", $text);
    def out as list of string;
    for (def e in enzymes()) {
        if (len($e.site) > len($clean)) {
            continue;
        }
        # The exact test is written out here rather than called, because passing
        # the sequence into a helper copies it - Jennifer arguments are values -
        # and doing that once per enzyme dominated everything else. Sixty-seven
        # of the seventy-six sites take this path; only the degenerate ones pay
        # for the call below.
        if (isExactSite($e.site)) {
            if (binary.indexOf($buf, encoding.encode("utf-8", $e.site)) >= 0) {
                $out[] = $e.name;
            }
        } elseif (hasSite($buf, $e.site)) {
            $out[] = $e.name;
        }
    }
    return $out;
}

/**
 * The length of the longest recognition sequence in the table.
 *
 * @return {int} the length
 * @internal
 */
func longestSite() {
    def most as int init 1;
    for (def e in enzymes()) {
        $most = math.max($most, len($e.site));
    }
    return $most;
}

/**
 * Does this recognition sequence occur at all?
 *
 * The presence-only counterpart of `matchIupac`, and the reason
 * `enzymesCutting` is usable on a real sequence. It stops at the first hit and
 * never builds a `Match`, which for a table of 76 enzymes over a few kilobases
 * is the difference between seconds and milliseconds.
 *
 * @param hay {bytes} the sequence to search, already validated
 * @param needle {string} an IUPAC recognition sequence
 * @return {bool} true when the site occurs at least once
 * @internal
 */
func hasSite(hay as bytes, needle as string) {
    # Sixty-seven of the seventy-six enzymes recognise an exact sequence, and
    # for those the whole question is one native substring search. Only the nine
    # degenerate sites need the interpreted scan below.
    if (isExactSite($needle)) {
        return binary.indexOf($hay, encoding.encode("utf-8", $needle)) >= 0;
    }
    # A degenerate site stands for a small set of concrete ones - `CCWGG` is two
    # sequences, `GANTC` four - and each of those can go to the native search
    # too. Nine of the deck's enzymes take this path; scanned interpreted, they
    # would account for the entire cost of scanning the table.
    def concrete as list of string init expandSite($needle, MAX_SITE_EXPANSION);
    if (len($concrete) > 0) {
        for (def pattern in $concrete) {
            if (binary.indexOf($hay, encoding.encode("utf-8", $pattern)) >= 0) {
                return true;
            }
        }
        return false;
    }
    def expansions as list of bytes;
    for (def code in strings.chars($needle)) {
        $expansions[] = encoding.encode("utf-8", expandIupac($code));
    }
    def m as int init len($needle);
    def anchor as int init anchorByte($expansions[0]);
    def last as int init len($hay) - $m;
    for (def i as int init 0; $i <= $last; $i = $i + 1) {
        if ($anchor >= 0 and $hay[$i] != $anchor) {
            continue;
        }
        if (iupacHitAt($hay, $i, $expansions, $m)) {
            return true;
        }
    }
    return false;
}

/**
 * How many concrete sequences a degenerate site may expand into before the
 * expansion is abandoned as not worth it.
 *
 * `GAANNNNTTC` is the widest site in the table at 256, so the cap only bites
 * for something far more ambiguous than any real recognition sequence - which
 * then falls back to the interpreted scan rather than allocating a huge list.
 */
def const MAX_SITE_EXPANSION as int init 1024;

/**
 * Every concrete sequence a degenerate pattern admits.
 *
 * @param needle {string} the pattern, in IUPAC codes
 * @param maxPatterns {int} give up beyond this many
 * @return {list of string} the concrete sequences, or empty when the expansion
 *         would exceed `maxPatterns`
 * @internal
 */
func expandSite(needle as string, maxPatterns as int) {
    def out as list of string;
    $out[] = "";
    for (def code in strings.chars($needle)) {
        def bases as string init expandIupac($code);
        if (len($out) * len($bases) > $maxPatterns) {
            def abandoned as list of string;
            return $abandoned;
        }
        def next as list of string;
        for (def prefix in $out) {
            for (def base in strings.chars($bases)) {
                $next[] = $prefix + $base;
            }
        }
        $out = $next;
    }
    return $out;
}

/**
 * Is every position of this pattern an unambiguous base?
 *
 * When it is, the pattern is a plain substring and the search can be handed to
 * `binary.indexOf` rather than walked here.
 *
 * @param needle {string} the pattern
 * @return {bool} true when the pattern holds only A, C, G, T or U
 * @internal
 */
func isExactSite(needle as string) {
    def buf as bytes init encoding.encode("utf-8", $needle);
    def n as int init len($buf);
    for (def i as int init 0; $i < $n; $i = $i + 1) {
        def c as int init $buf[$i];
        if ($c != 65 and $c != 67 and $c != 71 and $c != 84 and $c != 85) {
            return false;
        }
    }
    return true;
}

/**
 * The one byte a pattern's first position demands, or -1 when it admits several.
 *
 * An unambiguous first base turns the scan's rejection test into a single
 * integer compare. An ambiguous one (`RCATGY`, `YACGTR`) gives up the fast path
 * and falls through to the full check, which is correct if slower - and only
 * two enzymes in the table are in that position.
 *
 * @param expansion {bytes} the bases the first pattern position admits
 * @return {int} the sole admitted byte, or -1 when there is more than one
 * @internal
 */
func anchorByte(expansion as bytes) {
    if (len($expansion) == 1) {
        return $expansion[0];
    }
    return -1;
}

/**
 * The enzymes in the table with no site in the sequence: the complement of
 * `enzymesCutting`.
 *
 * @param s {string} a DNA sequence
 * @param opts? {SearchOptions} `circular` counts a site spanning the origin; left out, linear
 * @return {list of string} enzyme names, alphabetical
 * @throws {Error} kind "bioinformatics" when the sequence is empty or not DNA
 */
export func nonCutters(s as string, opts? as SearchOptions) as list of string {
    def cutting as map of string to bool;
    for (def name in enzymesCutting($s, $opts)) {
        $cutting[$name] = true;
    }
    def out as list of string;
    for (def e in enzymes()) {
        if (not maps.has($cutting, $e.name)) {
            $out[] = $e.name;
        }
    }
    return $out;
}

# ----------------------------------------------------------------- the digest

/**
 * One piece of a digested sequence.
 *
 * @field start {int} 0-based offset of the fragment's first base in the
 *        original sequence
 * @field end {int} 0-based offset one past its last base; for the fragment that
 *        wraps the origin of a circular sequence this is at most `start`
 * @field length {int} the fragment's length in bases
 * @field sequence {string} the fragment itself
 */
export def struct Fragment {
    start as int,
    end as int,
    length as int,
    sequence as string
};

/**
 * Cut a sequence with the named enzymes and return the pieces.
 *
 * Cuts are made on the top strand at each enzyme's `cutTop` offset; the bottom
 * strand's stagger is described by `Enzyme.overhang`, not reflected in the
 * lengths. Coinciding cuts count once, and a cut at offset 0 or at the end of a
 * linear sequence is ignored; on a circle it is a cut at offset 0. On a circle
 * a site spanning the origin is found too, and a site longer than the sequence
 * is not looked for.
 *
 * Linear: no site gives the whole sequence, n cuts give n + 1 fragments.
 * Circular: no site gives one fragment `0..len`; n cuts give n fragments, the
 * last running from the last cut through the origin, so its `end` is not greater
 * than its `start` (equal when there is one cut, the linearised plasmid).
 *
 * @param s {string} a DNA sequence
 * @param names {list of string} enzyme names, any case
 * @param circular {bool} true to treat the sequence as a closed circle
 * @return {list of Fragment} the pieces, ordered by their start position
 * @throws {Error} kind "bioinformatics" when the sequence is empty or not DNA, or an
 *         enzyme is not in the table
 * @example bioseq.restrictionDigest($plasmid, ["EcoRI"], true)
 */
export func restrictionDigest(
    s as string,
    names as list of string,
    circular as bool) as list of Fragment {
    def clean as string init requireDna($s);
    def n as int init len($clean);
    def sites as list of Site;
    if ($circular) {
        for (def e in namedEnzymes($names)) {
            for (def site in circularSites($clean, $e)) {
                $sites[] = $site;
            }
        }
    } else {
        $sites = restrictionSites($clean, $names);
    }

    def cuts as list of int;
    def seen as map of int to bool;
    for (def site in $sites) {
        def cut as int init $site.cut % $n;
        if (($cut > 0 or $circular) and not maps.has($seen, $cut)) {
            $seen[$cut] = true;
            $cuts[] = $cut;
        }
    }
    $cuts = lists.sort($cuts);

    def out as list of Fragment;
    if (len($cuts) == 0) {
        $out[] = Fragment{start: 0, end: $n, length: $n, sequence: $clean};
        return $out;
    }
    if (not $circular) {
        def from as int init 0;
        for (def cut in $cuts) {
            $out[] = Fragment{
                start: $from,
                end: $cut,
                length: $cut - $from,
                sequence: $clean[$from..$cut]
            };
            $from = $cut;
        }
        $out[] = Fragment{start: $from, end: $n, length: $n - $from, sequence: $clean[$from..$n]};
        return $out;
    }
    # circular: each cut runs to the next, and the last wraps to the first
    for (def i as int init 0; $i < len($cuts); $i = $i + 1) {
        def from as int init $cuts[$i];
        if ($i + 1 < len($cuts)) {
            def upto as int init $cuts[$i + 1];
            $out[] = Fragment{
                start: $from,
                end: $upto,
                length: $upto - $from,
                sequence: $clean[$from..$upto]
            };
        } else {
            def upto as int init $cuts[0];
            $out[] = Fragment{
                start: $from,
                end: $upto,
                length: $n - $from + $upto,
                sequence: $clean[$from..$n] + $clean[0..$upto]
            };
        }
    }
    return $out;
}
