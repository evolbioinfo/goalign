package align

import (
	"strings"
	"testing"
)

func TestAlignCodonStringsEliminatesCompensating1NtFrameshift(t *testing.T) {
	// Real H5N1 HA motif (EPI_ISL_20192666 vs A/goose/Guangdong/1/1996, codons 148..162):
	// Standard EDNAFULL_N0 with gapopen=-10 inserts two compensating 1-nt gaps
	// (CAT GGG AG- vs CA- GGG AGC), corrupting codon 156 (GCA=A) into '/'.
	// Codon-aware alignment must keep the entire stretch strictly ungapped and in-frame.
	ref := "TCCAATCATGATGCCTCATCAGGGGTGAGCTCAGCATGTCCATACCATGGGAGGTCCTCCTTTTTCAGAAATGTGGTATGGC"
	qry := "CCAAATCATGAAACATCACTAGGGATGAGCGCAGCTTGTCCATACCAGGGAGCACCCTCCTTTTTCAGAAATGTGGTGTGGC"
	// Trim to complete codons (81 nt = 27 codons)
	ref = ref[:81]
	qry = qry[:81]

	// First confirm the nucleotide aligner with gapopen=-10 actually triggers the artifact
	ntRes := AlignGlobalStrings(ref, qry, DefaultDNAN0GlobalConfig())
	if !HasFrameshiftOrSplitCodonGap(ntRes.AlignedA, ntRes.AlignedB) {
		t.Fatalf("expected EDNAFULL_N0 (gapopen=-10) to trigger split-codon gap on test motif:\n%s\n%s", ntRes.AlignedA, ntRes.AlignedB)
	}

	// RefineCDSAlignment must recover the exact ungapped in-frame alignment
	refRes := RefineCDSAlignment(ntRes.AlignedA, ntRes.AlignedB, DefaultCodonAlignConfig())
	if refRes.Gaps != 0 {
		t.Fatalf("expected 0 gaps after codon refinement, got %d:\n%s\n%s", refRes.Gaps, refRes.AlignedA, refRes.AlignedB)
	}
	if HasFrameshiftOrSplitCodonGap(refRes.AlignedA, refRes.AlignedB) {
		t.Fatalf("refined alignment still reports split-codon gap:\n%s\n%s", refRes.AlignedA, refRes.AlignedB)
	}
	if refRes.AlignedA != ref || refRes.AlignedB != qry {
		t.Fatalf("expected exact ungapped alignment:\ngot A:  %s\nwant A: %s\ngot B:  %s\nwant B: %s",
			refRes.AlignedA, ref, refRes.AlignedB, qry)
	}
}

func TestAlignCodonStringsPlaces3NtDeletionOnCodonBoundary(t *testing.T) {
	// 5-codon deletion (15 nt, mimicking H7N9 NA stalk deletion) inside a coding sequence
	ref := "ATGGAGAGAATAAAAGAACTAAGAGATCTAATGTCGCAGTCCCGCACTCGCGAGATACTCACTAAGACCACTGTGGACCAT"
	// Delete codons 6..10 (15 nt starting at offset 18)
	qry := ref[:18] + ref[33:]

	res := AlignCodonStrings(ref, qry, DefaultCodonAlignConfig())
	if HasFrameshiftOrSplitCodonGap(res.AlignedA, res.AlignedB) {
		t.Fatalf("expected 15-nt deletion strictly on codon boundaries:\n%s\n%s", res.AlignedA, res.AlignedB)
	}
	if res.AlignedA != ref {
		t.Fatalf("expected no gaps in ref:\ngot:  %s\nwant: %s", res.AlignedA, ref)
	}
	if strings.ReplaceAll(res.AlignedB, "-", "") != qry {
		t.Fatalf("aligned query corrupted sequence content")
	}
	if res.Gaps != 15 {
		t.Fatalf("expected 15 gap characters, got %d:\n%s\n%s", res.Gaps, res.AlignedA, res.AlignedB)
	}
}

func TestAlignCodonStringsHandlesGenuine1NtFrameshift(t *testing.T) {
	ref := "ATGGAGAGAATAAAAGAACTAAGAGATCTAATGTCGCAGTCCCGCACTCGCGAGATACTCACTAAGACCACTGTGGACCAT"
	// Genuine single-nucleotide deletion at position 37 (middle of sequence)
	qry := ref[:37] + ref[38:]

	res := AlignCodonStrings(ref, qry, DefaultCodonAlignConfig())
	if strings.ReplaceAll(res.AlignedA, "-", "") != ref {
		t.Fatalf("aligned ref corrupted content")
	}
	if strings.ReplaceAll(res.AlignedB, "-", "") != qry {
		t.Fatalf("aligned qry corrupted content")
	}
	// Only 1 gap should be introduced and the rest of the sequence should align cleanly
	if res.Gaps != 1 {
		t.Fatalf("expected 1 gap for genuine 1-nt frameshift, got %d:\n%s\n%s", res.Gaps, res.AlignedA, res.AlignedB)
	}
}

func TestAlignCodonStringsNeutralXAcrossNStretch(t *testing.T) {
	ref := "ATGGAGAGAATAAAAGAACTAAGAGATCTAATGTCGCAGTCCCGCACTCGCGAG"
	qry := "ATGGAGAGAATAAAANNNNNNNNNNNNNNNATGTCGCAGTCCCGCACTCGCGAG"

	res := AlignCodonStrings(ref, qry, DefaultCodonAlignConfig())
	if res.Gaps != 0 {
		t.Fatalf("expected 0 gaps across N stretch, got %d:\n%s\n%s", res.Gaps, res.AlignedA, res.AlignedB)
	}
}
