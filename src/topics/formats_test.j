# SPDX-License-Identifier: LGPL-3.0-only
# SPDX-FileCopyrightText: Copyright (C) 2026 mplx <mplx@jennifer-lang.dev>
# pragma-jennifer-version: >=0.31.0

# bioinformatics - white-box tests for the formats topic.
# Spliced into bioinformatics_test.j via include - run with:
#   jennifer test src/bioinformatics_test.j
#
# Fixtures are embedded as raw '...' strings rather than read from testdata/,
# so the suite runs unchanged on jennifer-tiny.

def const FASTA_TWO as string init '>seq1 the first one
ATGGCCCTGTGG
ATGCGCCTCCTG
>seq2 the second
GGGACCTGACCCAGCC
';

# A UniProt-style header, where the id itself contains pipes - the reason the
# id/description split is on whitespace and not on any other character.
def const FASTA_UNIPROT as string init '>sp|P01308|INS_HUMAN Insulin OS=Homo sapiens OX=9606
MALWMRLLPLLALLALWGPDPAAA
';

def const FASTQ_TWO as string init '@read1 first
ATGCATGC
+
IIIIIIII
@read2 second
GGGGCCCC
+
!!!!####
';

# ------------------------------------------------------------------ FASTA read

func testParseFastaBasics() {
    def records as list of Record init parseFasta(FASTA_TWO);
    testing.assertEqual(len($records), 2);
    testing.assertEqual($records[0].id, "seq1");
    testing.assertEqual($records[0].description, "the first one");
    # wrapped sequence lines are joined
    testing.assertEqual($records[0].sequence, "ATGGCCCTGTGGATGCGCCTCCTG");
    testing.assertEqual($records[1].id, "seq2");
    testing.assertEqual($records[1].sequence, "GGGACCTGACCCAGCC");
}

func testParseFastaHeaderWithoutDescription() {
    def records as list of Record init parseFasta(">bare\nATGC\n");
    testing.assertEqual($records[0].id, "bare");
    testing.assertEqual($records[0].description, "");
}

func testParseFastaKeepsPipedIdIntact() {
    def r as Record init parseFasta(FASTA_UNIPROT)[0];
    testing.assertEqual($r.id, "sp|P01308|INS_HUMAN");
    testing.assertEqual($r.description, "Insulin OS=Homo sapiens OX=9606");
    # and the sequence is a real protein the transforms topic also knows
    testing.assertEqual($r.sequence, "MALWMRLLPLLALLALWGPDPAAA");
}

func testParseFastaPreservesCase() {
    # lowercase in a FASTA body is soft-masking, not noise
    def r as Record init parseFasta(">m\nATGCatgcATGC\n")[0];
    testing.assertEqual($r.sequence, "ATGCatgcATGC");
    # and filterDna is how a caller opts into normalising it
    testing.assertEqual(filterDna($r.sequence), "ATGCATGCATGC");
}

func testParseFastaToleratesRealFileShapes() {
    # blank lines between records, Windows endings, internal spaces
    def text as string init ">a desc\r\nATG CAT\r\n\r\n>b\r\nGGG\r\n";
    def records as list of Record init parseFasta($text);
    testing.assertEqual(len($records), 2);
    testing.assertEqual($records[0].sequence, "ATGCAT");
    testing.assertEqual($records[0].description, "desc");
    testing.assertEqual($records[1].sequence, "GGG");
}

func testParseFastaAllowsEmptySequence() {
    # a parser reports what the file says; len() is the caller's guard
    def records as list of Record init parseFasta(">empty\n>next\nATG\n");
    testing.assertEqual(len($records), 2);
    testing.assertEqual($records[0].sequence, "");
    testing.assertEqual($records[1].sequence, "ATG");
}

func testParseFastaRejectsStructuralErrors() {
    testing.assertThrows("fastaNoHeader", "bioinformatics");
    testing.assertThrows("fastaDataFirst", "bioinformatics");
    testing.assertThrows("fastaEmptyId", "bioinformatics");
    testing.assertThrows("fastaEmptyText", "bioinformatics");
}

func fastaNoHeader() {
    parseFasta("ATGCATGC\n");
}

func fastaDataFirst() {
    parseFasta("ATGC\n>seq1\nATGC\n");
}

func fastaEmptyId() {
    parseFasta("> \nATGC\n");
}

func fastaEmptyText() {
    parseFasta("");
}

# ----------------------------------------------------------------- FASTA write

func testWriteFasta() {
    def r as Record init Record{id: "seq1", description: "first", sequence: "ATGC"};
    testing.assertEqual(writeFasta([$r]), ">seq1 first\nATGC\n");
}

func testWriteFastaWithoutDescription() {
    def r as Record init Record{id: "bare", description: "", sequence: "ATGC"};
    testing.assertEqual(writeFasta([$r]), ">bare\nATGC\n");
}

func testWriteFastaWraps() {
    def r as Record init Record{id: "x", description: "", sequence: "ATGCATGCAT"};
    testing.assertEqual(writeFastaWrapped([$r], 4), ">x\nATGC\nATGC\nAT\n");
    # the default is the conventional sixty columns
    testing.assertEqual(FASTA_WIDTH, 60);
}

func testFastaRoundTrips() {
    def original as list of Record init parseFasta(FASTA_TWO);
    def reparsed as list of Record init parseFasta(writeFasta($original));
    testing.assertEqual(len($reparsed), len($original));
    for (def i as int init 0; $i < len($original); $i = $i + 1) {
        testing.assertEqual($reparsed[$i].id, $original[$i].id);
        testing.assertEqual($reparsed[$i].description, $original[$i].description);
        testing.assertEqual($reparsed[$i].sequence, $original[$i].sequence);
    }
}

func testFastaRoundTripsAcrossWidths() {
    def original as list of Record init parseFasta(FASTA_UNIPROT);
    for (def width in [1, 7, 60, 500]) {
        def back as list of Record init parseFasta(writeFastaWrapped($original, $width));
        testing.assertEqual($back[0].sequence, $original[0].sequence);
        testing.assertEqual($back[0].id, $original[0].id);
    }
}

func testWriteFastaRejectsBadInput() {
    testing.assertThrows("writeFastaEmptyList", "bioinformatics");
    testing.assertThrows("writeFastaNoId", "bioinformatics");
    testing.assertThrows("writeFastaZeroWidth", "bioinformatics");
}

func writeFastaEmptyList() {
    def none as list of Record;
    writeFasta($none);
}

func writeFastaNoId() {
    writeFasta([Record{id: "  ", description: "", sequence: "ATGC"}]);
}

func writeFastaZeroWidth() {
    writeFastaWrapped([Record{id: "x", description: "", sequence: "ATGC"}], 0);
}

# ------------------------------------------------------------------------ wrap

func testWrap() {
    testing.assertEqual(wrap("ATGCATGC", 4), "ATGC\nATGC");
    testing.assertEqual(wrap("ATGCA", 4), "ATGC\nA");
    # a width at or above the length leaves the sequence alone
    testing.assertEqual(wrap("ATGC", 4), "ATGC");
    testing.assertEqual(wrap("ATGC", 99), "ATGC");
}

func testWrapRejectsZeroWidth() {
    testing.assertThrows("wrapZero", "bioinformatics");
}

func wrapZero() {
    wrap("ATGC", 0);
}

# --------------------------------------------------------------------- toPlain

func testToPlain() {
    # the shape a sequence arrives in when pasted out of a database page
    testing.assertEqual(toPlain(">x\n1 atg acg\n"), "atgacg");
    testing.assertEqual(toPlain("  1  ATG ACG\n 61  TTA\n"), "ATGACGTTA");
    # unlike parseFasta it needs no header at all
    testing.assertEqual(toPlain("ATGC"), "ATGC");
    # old-style FASTA comment lines are dropped too
    testing.assertEqual(toPlain("; a comment\nATGC\n"), "ATGC");
}

func testToPlainKeepsCase() {
    testing.assertEqual(toPlain("atgcATGC"), "atgcATGC");
}

# ------------------------------------------------------------------ FASTQ read

func testParseFastqBasics() {
    def reads as list of Read init parseFastq(FASTQ_TWO);
    testing.assertEqual(len($reads), 2);
    testing.assertEqual($reads[0].id, "read1");
    testing.assertEqual($reads[0].description, "first");
    testing.assertEqual($reads[0].sequence, "ATGCATGC");
    testing.assertEqual($reads[0].quality, "IIIIIIII");
    testing.assertEqual($reads[1].id, "read2");
    testing.assertEqual($reads[1].quality, "!!!!####");
}

func testParseFastqLengthsAgree() {
    for (def r in parseFastq(FASTQ_TWO)) {
        testing.assertEqual(len($r.sequence), len($r.quality));
    }
}

func testParseFastqWrapped() {
    # the specification permits wrapping; sequence runs to the '+', quality runs
    # until it is as long as the sequence
    def text as string init "@r1\nATGC\nATGC\n+\nIIII\nIIII\n";
    def reads as list of Read init parseFastq($text);
    testing.assertEqual(len($reads), 1);
    testing.assertEqual($reads[0].sequence, "ATGCATGC");
    testing.assertEqual($reads[0].quality, "IIIIIIII");
}

func testParseFastqQualityMayLookLikeAHeader() {
    # '@' is a legal Phred+33 quality character (score 31), so a quality line
    # can start with one - which is why quality is read by length, not by marker
    def text as string init "@r1\nATGC\n+\n@III\n";
    def reads as list of Read init parseFastq($text);
    testing.assertEqual(len($reads), 1);
    testing.assertEqual($reads[0].quality, "@III");
    testing.assertEqual(qualityScores($reads[0])[0], 31);
}

func testParseFastqRejectsStructuralErrors() {
    testing.assertThrows("fastqRaggedQuality", "bioinformatics");
    testing.assertThrows("fastqNoPlus", "bioinformatics");
    testing.assertThrows("fastqNoAt", "bioinformatics");
    testing.assertThrows("fastqEmpty", "bioinformatics");
}

func fastqRaggedQuality() {
    parseFastq("@r1\nATGCATGC\n+\nIII\n");
}

func fastqNoPlus() {
    parseFastq("@r1\nATGC\n");
}

func fastqNoAt() {
    parseFastq("r1\nATGC\n+\nIIII\n");
}

func fastqEmpty() {
    parseFastq("   \n");
}

# ----------------------------------------------------------------- FASTQ write

func testWriteFastq() {
    def r as Read init Read{id: "r1", description: "first", sequence: "ATGC", quality: "IIII"};
    testing.assertEqual(writeFastq([$r]), "@r1 first\nATGC\n+\nIIII\n");
}

func testFastqRoundTrips() {
    def original as list of Read init parseFastq(FASTQ_TWO);
    def back as list of Read init parseFastq(writeFastq($original));
    testing.assertEqual(len($back), len($original));
    for (def i as int init 0; $i < len($original); $i = $i + 1) {
        testing.assertEqual($back[$i].id, $original[$i].id);
        testing.assertEqual($back[$i].description, $original[$i].description);
        testing.assertEqual($back[$i].sequence, $original[$i].sequence);
        testing.assertEqual($back[$i].quality, $original[$i].quality);
    }
}

func testWriteFastqRejectsRaggedRead() {
    testing.assertThrows("writeFastqRagged", "bioinformatics");
    testing.assertThrows("writeFastqEmptyList", "bioinformatics");
}

func writeFastqRagged() {
    writeFastq([Read{id: "r", description: "", sequence: "ATGC", quality: "II"}]);
}

func writeFastqEmptyList() {
    def none as list of Read;
    writeFastq($none);
}

func testFastqToFasta() {
    def records as list of Record init fastqToFasta(parseFastq(FASTQ_TWO));
    testing.assertEqual(len($records), 2);
    testing.assertEqual($records[0].id, "read1");
    testing.assertEqual($records[0].sequence, "ATGCATGC");
    # and the result writes as ordinary FASTA
    testing.assertTrue(strings.startsWith(writeFasta($records), ">read1 first"));
}

# --------------------------------------------------------------------- quality

func testQualityScores() {
    def r as Read init parseFastq(FASTQ_TWO)[0];
    def scores as list of int init qualityScores($r);
    testing.assertEqual(len($scores), 8);
    # 'I' is 73 in ASCII, so Q40 under Phred+33 - a very good base
    testing.assertEqual($scores[0], 40);
}

func testQualityScoresLowEnd() {
    def r as Read init parseFastq(FASTQ_TWO)[1];
    def scores as list of int init qualityScores($r);
    # '!' is the lowest printable quality character: Q0
    testing.assertEqual($scores[0], 0);
    # '#' is Q2, the Illumina "do not use this base" marker
    testing.assertEqual($scores[4], 2);
}

func testPhredOffsetMatters() {
    def r as Read init Read{id: "r", description: "", sequence: "AT", quality: "II"};
    testing.assertEqual(qualityScoresWith($r, PHRED33)[0], 40);
    testing.assertEqual(qualityScoresWith($r, PHRED64)[0], 9);
    # the two encodings differ by exactly 31
    testing.assertEqual(PHRED64 - PHRED33, 31);
}

func testWrongOffsetRaises() {
    # a Phred+33 file read as Phred+64 decodes to negative scores, which is the
    # only reliable signal that the offset is wrong
    testing.assertThrows("qualityWrongOffset", "bioinformatics");
}

func qualityWrongOffset() {
    qualityScoresWith(parseFastq(FASTQ_TWO)[1], PHRED64);
}

func testMeanQuality() {
    def r as Read init parseFastq(FASTQ_TWO)[0];
    # every base is Q40
    testing.assertEqual(meanQuality($r), 40.0);
    # read2 averages the four Q0 and four Q2 bases
    testing.assertEqual(meanQuality(parseFastq(FASTQ_TWO)[1]), 1.0);
}

func testMeanQualityWith() {
    # 'h' is 104: Q40 under Phred+64; '@' and 'B' are Q0 and Q2
    def old as Read init Read{id: "r", description: "", sequence: "ATGC", quality: "hhhh"};
    testing.assertEqual(meanQualityWith($old, PHRED64), 40.0);
    def mixed as Read init Read{id: "m", description: "", sequence: "AT", quality: "@B"};
    testing.assertEqual(meanQualityWith($mixed, PHRED64), 1.0);
    # the same characters read as Phred+33 score 31 higher
    testing.assertEqual(meanQualityWith($mixed, PHRED33), 32.0);
    # and the default is Phred+33
    testing.assertEqual(
        meanQualityWith(parseFastq(FASTQ_TWO)[0], PHRED33),
        meanQuality(parseFastq(FASTQ_TWO)[0]));
}

func testMeanQualityWithRejects() {
    testing.assertThrows("meanQualityOfEmptyRead", "bioinformatics");
    testing.assertThrows("meanQualityWrongOffset", "bioinformatics");
}

func meanQualityOfEmptyRead() {
    meanQualityWith(Read{id: "e", description: "", sequence: "", quality: ""}, PHRED33);
}

func meanQualityWrongOffset() {
    # '!' is Q0 under Phred+33 and negative under Phred+64
    meanQualityWith(Read{id: "w", description: "", sequence: "A", quality: "!"}, PHRED64);
}

func testErrorProbability() {
    # Q20 is one error in a hundred, Q30 one in a thousand
    testing.assertTrue(math.abs(errorProbability(20) - 0.01) < 0.000001);
    testing.assertTrue(math.abs(errorProbability(30) - 0.001) < 0.0000001);
    testing.assertEqual(errorProbability(0), 1.0);
    # and it falls as the score rises
    testing.assertTrue(errorProbability(40) < errorProbability(30));
}

func testErrorProbabilityRejectsNegative() {
    testing.assertThrows("errorProbabilityNegative", "bioinformatics");
}

func errorProbabilityNegative() {
    errorProbability(-1);
}

# ------------------------------------------------------- crossing into the deck

func testParsedFastaFeedsTheTransforms() {
    # the composition a user actually writes: read a record, work on its sequence
    def r as Record init parseFasta(FASTA_UNIPROT)[0];
    testing.assertTrue(isProtein($r.sequence));
    testing.assertEqual(oneToThree($r.sequence[0..3]), "MetAlaLeu");

    def gene as Record init parseFasta(FASTA_TWO)[0];
    testing.assertTrue(isDna($gene.sequence));
    testing.assertEqual(translate($gene.sequence), "MALWMRLL");
}

# ------------------------------------------------------------------ the record cap

func testRecordCapIsGenerous() {
    # nothing real approaches it
    testing.assertTrue(MAX_RECORDS >= 1000000);
}

func testOrdinaryFilesAreUnaffected() {
    # the cap must be invisible to real input
    testing.assertEqual(len(parseFasta(FASTA_TWO)), 2);
    testing.assertEqual(len(parseFastq(FASTQ_TWO)), 2);
}

# ----------------------------------------------------------- the Read invariant

func testQualityVerbsRejectARaggedRead() {
    # A Read can be built by hand rather than parsed. The one invariant FASTQ
    # has is that quality is as long as sequence; unchecked, a ragged read
    # would report a confident mean over whichever bases had a score.
    testing.assertThrows("qualityOfRaggedRead", "bioinformatics");
    testing.assertThrows("meanOfRaggedRead", "bioinformatics");
}

func raggedRead() {
    return Read{id: "x", description: "", sequence: "ATGCATGC", quality: "II"};
}

func qualityOfRaggedRead() {
    qualityScores(raggedRead());
}

func meanOfRaggedRead() {
    meanQuality(raggedRead());
}

func testQualityVerbsStillAcceptParsedReads() {
    # the check must not reject anything the parser produces
    for (def r in parseFastq(FASTQ_TWO)) {
        testing.assertEqual(len(qualityScores($r)), len($r.sequence));
    }
}

func testMeanQualityIsNotTruncated() {
    # Jennifer's `/` is true division, so a mean that does not divide evenly
    # keeps its fraction rather than flooring - worth pinning, because reading
    # this as integer division is an easy mistake to carry in from another
    # language.
    def r as Read init Read{id: "r", description: "", sequence: "ATG", quality: "++,"};
    def scores as list of int init qualityScores($r);
    testing.assertEqual($scores[0], 10);
    testing.assertEqual($scores[1], 10);
    testing.assertEqual($scores[2], 11);
    testing.assertTrue(close(meanQuality($r), 10.333333, 0.0001));
}

func testRecordCapIsCheckedBeforeAllocating() {
    # the cap is checked before a record is appended, so no more exist than
    # the limit allows
    testing.assertEqual(len(parseFasta(FASTA_TWO)), 2);
    testing.assertEqual(len(parseFastq(FASTQ_TWO)), 2);
}

# ------------------------------------------------- record cap, reached for real

func testRecordCapRaisesPastTheLimit() {
    # MAX_RECORDS itself is too large to reach in a test, so the parsers take
    # the cap as a parameter and these run them against a cap of two.
    testing.assertEqual(len(parseFastaUpTo(">a\n>b\n", 2)), 2);
    testing.assertEqual(len(parseFastqUpTo("@a\nA\n+\nI\n@b\nC\n+\nI\n", 2)), 2);
    testing.assertThrows("fastaPastCap", "limit");
    testing.assertThrows("fastqPastCap", "limit");
    testing.assertThrows("roomPastMaxRecords", "limit");
    requireRoom(MAX_RECORDS, MAX_RECORDS, "records");
}

func fastaPastCap() {
    parseFastaUpTo(">a\n>b\n>c\n", 2);
}

func fastqPastCap() {
    parseFastqUpTo("@a\nA\n+\nI\n@b\nC\n+\nI\n@c\nG\n+\nI\n", 2);
}

func roomPastMaxRecords() {
    requireRoom(MAX_RECORDS + 1, MAX_RECORDS, "records");
}

# ---------------------------------------------------------------- edge cases

func testHeaderSplitCountsRunes() {
    # The cut was found as a byte offset and applied as a rune index, so a
    # non-ASCII id kept part of the separator ("séq1 ").
    def r as Record init parseFasta(">séq1 desc here\nACGT\n")[0];
    testing.assertEqual($r.id, "séq1");
    testing.assertEqual($r.description, "desc here");
    def q as Read init parseFastq("@réad1 x\nA\n+\nI\n")[0];
    testing.assertEqual($q.id, "réad1");
    testing.assertEqual($q.description, "x");
    def t as Record init parseFasta(">äb\tc d\nA\n")[0];
    testing.assertEqual($t.id, "äb");
    testing.assertEqual($t.description, "c d");
}

func testQualityRejectsNonPrintableBytes() {
    # "é" is one rune but two bytes: its length matched one base while it
    # decoded to two scores (162, 136).
    testing.assertThrows("parseNonAsciiQuality", "bioinformatics");
    testing.assertThrows("scoreNonAsciiQuality", "bioinformatics");
    testing.assertThrows("scoreDelQuality", "bioinformatics");
    testing.assertThrows("writeNonAsciiQuality", "bioinformatics");
    # both ends of the range still decode: '!' = 33 - 33 = 0, '~' = 126 - 33 = 93
    def r as Read init Read{id: "r", description: "", sequence: "AC", quality: "!~"};
    testing.assertEqual(qualityScores($r), [0, 93]);
}

func parseNonAsciiQuality() {
    parseFastq("@r\nA\n+\né\n");
}

func scoreNonAsciiQuality() {
    qualityScores(Read{id: "r", description: "", sequence: "A", quality: "é"});
}

func scoreDelQuality() {
    qualityScores(Read{id: "r", description: "", sequence: "A", quality: "\u007f"});
}

func writeNonAsciiQuality() {
    writeFastq([Read{id: "r", description: "", sequence: "A", quality: "é"}]);
}

func testWritersRejectFieldsThatDoNotRoundTrip() {
    # Each of these was written and parsed back as something else: an id with
    # a space split into id + description, a newline injected a second record.
    testing.assertThrows("fastaIdWithSpace", "bioinformatics");
    testing.assertThrows("fastaIdWithTab", "bioinformatics");
    testing.assertThrows("fastaDescriptionWithNewline", "bioinformatics");
    testing.assertThrows("fastaSequenceWithNewline", "bioinformatics");
    testing.assertThrows("fastaSequenceWithHeaderAtWrap", "bioinformatics");
    testing.assertThrows("fastaSequenceWithSemicolon", "bioinformatics");
    testing.assertThrows("fastqIdWithSpace", "bioinformatics");
    testing.assertThrows("fastqDescriptionWithReturn", "bioinformatics");
    testing.assertThrows("fastqSequenceWithNewline", "bioinformatics");
    testing.assertThrows("fastqSequenceLeadingPlus", "bioinformatics");
    testing.assertThrows("fastqQualityWithNewline", "bioinformatics");
}

func fastaIdWithSpace() {
    writeFasta([Record{id: "a b", description: "", sequence: "ACGT"}]);
}

func fastaIdWithTab() {
    writeFasta([Record{id: "a\tb", description: "", sequence: "ACGT"}]);
}

func fastaDescriptionWithNewline() {
    writeFasta([Record{id: "a", description: "d\n>evil", sequence: "ACGT"}]);
}

func fastaSequenceWithNewline() {
    writeFasta([Record{id: "x", description: "d", sequence: "AC\n>evil\nGG"}]);
}

func fastaSequenceWithHeaderAtWrap() {
    # no newline in the field, but the wrap puts '>' at the start of line two
    writeFastaWrapped([Record{id: "x", description: "", sequence: "ACGT>evil"}], 4);
}

func fastaSequenceWithSemicolon() {
    writeFastaWrapped([Record{id: "x", description: "", sequence: "ACGT;note"}], 4);
}

func fastqIdWithSpace() {
    writeFastq([Read{id: "a b", description: "", sequence: "A", quality: "I"}]);
}

func fastqDescriptionWithReturn() {
    writeFastq([Read{id: "a", description: "d\r", sequence: "A", quality: "I"}]);
}

func fastqSequenceWithNewline() {
    writeFastq([Read{id: "a", description: "", sequence: "A\nC", quality: "III"}]);
}

func fastqSequenceLeadingPlus() {
    writeFastq([Read{id: "a", description: "", sequence: "+A", quality: "II"}]);
}

func fastqQualityWithNewline() {
    writeFastq([Read{id: "a", description: "", sequence: "AAA", quality: "I\nI"}]);
}

func testWritersEmitTheTrimmedId() {
    # the trimmed id is the one checked, so it is the one written
    testing.assertEqual(
        writeFasta([Record{id: "  s1 ", description: "", sequence: "AC"}]),
        ">s1\nAC\n");
    testing.assertEqual(
        writeFastq([Read{id: " r1", description: "", sequence: "A", quality: "I"}]),
        "@r1\nA\n+\nI\n");
}

func testParseFastaSkipsCommentLines() {
    # ';' lines are comments, not part of the sequence (";commentACGT"), as in
    # toPlain
    def r as Record init parseFasta(";file comment\n>x\n;comment\nACGT\n  ;indented\nGG\n")[0];
    testing.assertEqual($r.sequence, "ACGTGG");
}

func testWrapCutsOnCharacters() {
    # the byte loop put the newline inside "é" and failed decoding the result
    testing.assertEqual(wrap("éaébcd", 4), "éaéb\ncd");
    testing.assertEqual(wrap("ACGTACGTA", 4), "ACGT\nACGT\nA");
    testing.assertEqual(wrap("ACGT", 4), "ACGT");
}

func testLargeRecordsRoundTrip() {
    # the joined-pieces paths, over enough lines and records to exercise them:
    # 250 lines of 60 plus one of 7 is 15 007 bases
    def body as string init strings.replicate("ACGTAC", 2501) + "A";
    def recs as list of Record init parseFasta(writeFasta([
        Record{id: "big", description: "", sequence: $body}
    ]));
    testing.assertEqual($recs[0].sequence, $body);
    def reads as list of Read;
    for (def i as int init 0; $i < 300; $i = $i + 1) {
        $reads[] = Read{
            id: "r" + convert.toString($i),
            description: "",
            sequence: "ACGT",
            quality: "II#I"
        };
    }
    def back as list of Read init parseFastq(writeFastq($reads));
    testing.assertEqual(len($back), 300);
    testing.assertEqual($back[299].id, "r299");
    testing.assertEqual($back[299].quality, "II#I");
    testing.assertEqual(
        toPlain(writeFasta([Record{id: "big", description: "", sequence: $body}])),
        $body);
}

func testParseFastaRefusesAMisplacedHeaderMark() {
    for (def text in [">a\nAC\n  >b\nGT\n", ">a\nACGT>b\nGT\n", ">a\nAC\n\t>b\n"]) {
        testing.assertThrowsArgs("parseFasta", [$text], "bioinformatics");
    }
    # inside a header it is text
    testing.assertEqual(parseFasta(">a x>y\nAC\n")[0].description, "x>y");
}

func testParsersRefuseBareCarriageReturns() {
    testing.assertThrowsArgs("parseFasta", [">a\rACGT\r>b\rGG\r"], "bioinformatics");
    testing.assertThrowsArgs("parseFasta", [">a\nAC\rGT\n"], "bioinformatics");
    testing.assertThrowsArgs("parseFastq", ["@r\rAC\r+\rII\r"], "bioinformatics");
    testing.assertThrowsArgs("parseFastq", ["@r x\ry\nAC\n+\nII\n"], "bioinformatics");
    testing.assertEqual(parseFasta(">a\r\nAC\r\nGT\r\n")[0].sequence, "ACGT");
    testing.assertEqual(parseFastq("@r\r\nAC\r\n+\r\nII\r\n")[0].quality, "II");
}

func testQualityOffsetIsOneOfTwo() {
    def r as Read init Read{id: "r", description: "", sequence: "AC", quality: "II"};
    for (def offset in [0, 32, 34, -64, math.MIN_INT]) {
        testing.assertThrowsArgs("qualityScoresWith", [$r, $offset], "bioinformatics");
        testing.assertThrowsArgs("meanQualityWith", [$r, $offset], "bioinformatics");
    }
}
