package align

import (
	"math"
	"strings"
	"testing"
)

func TestAlignGlobalStringsDNAAndBandedVsMyersMiller(t *testing.T) {
	a := "ATGGAGAGAATAAAAGAACTAAGAGATCTAATGTCGCAGTCCCGCACTCGCGAGATACTCACTAAGACCACTGTGGACCATATGGCCATAATCAAAAAGTACACAT"
	b := "ATGGAGAGAATAAAAGAACTAAGAGATCTATGTCGCAGTCCCGCACTCGCGAGATACTCACTAAGACCACTGTGGACCATATGGCCATAATCAAAAAGGGGTTACAC"

	cfgBanded := DefaultDNAN0GlobalConfig()
	resBanded := AlignGlobalStrings(a, b, cfgBanded)

	cfgExact := DefaultDNAN0GlobalConfig()
	cfgExact.MaxBandMem = 1 // Force exact linear-space Myers-Miller fallback
	resExact := AlignGlobalStrings(a, b, cfgExact)

	if math.Abs(resBanded.Score-resExact.Score) > 1e-6 {
		t.Fatalf("banded score %.2f != Myers-Miller score %.2f", resBanded.Score, resExact.Score)
	}
	if strings.ReplaceAll(resBanded.AlignedA, "-", "") != a || strings.ReplaceAll(resBanded.AlignedB, "-", "") != b {
		t.Fatalf("banded alignment corrupted sequence content")
	}
	if strings.ReplaceAll(resExact.AlignedA, "-", "") != a || strings.ReplaceAll(resExact.AlignedB, "-", "") != b {
		t.Fatalf("Myers-Miller alignment corrupted sequence content")
	}
}

func TestAlignGlobalNeutralNNoSpuriousGaps(t *testing.T) {
	ref := "ATGGAGAGAATAAAAGAACTAAGAGATCTAATGTCGCAGTCCCGCACTCGCG"
	qry := "ATGGAGAGAATNNNNNNNNNNAGAGATCTAATGTCGCAGTCCCGCACTCGCG"

	res := AlignGlobalStrings(ref, qry, DefaultDNAN0GlobalConfig())
	if res.Gaps != 0 {
		t.Fatalf("expected 0 gaps across N stretch with EDNAFULL_N0, got %d:\n%s\n%s", res.Gaps, res.AlignedA, res.AlignedB)
	}
	if res.Length != len(ref) {
		t.Fatalf("expected alignment length %d, got %d", len(ref), res.Length)
	}
}

func TestNewPwAlignerGlobalDNAAndProtein(t *testing.T) {
	// DNA via PairwiseAligner interface
	s1 := NewSequence("s1", []uint8("ATGGAGAGAATAAAAGAACTA"), "")
	s2 := NewSequence("s2", []uint8("ATGGAGAGAATNNNAGAACTA"), "")
	pw := NewPwAligner(s1, s2, ALIGN_ALGO_NW)
	pw.SetNeutralN(true)
	al, err := pw.Alignment()
	if err != nil {
		t.Fatalf("DNA ALIGN_ALGO_NW failed: %v", err)
	}
	if al.NbSequences() != 2 || pw.NbGaps() != 0 {
		t.Fatalf("unexpected DNA alignment: nbseq=%d gaps=%d len=%d", al.NbSequences(), pw.NbGaps(), pw.Length())
	}

	// Protein via PairwiseAligner interface (BLOSUM62)
	p1 := NewSequence("p1", []uint8("MERIKELRNLMSQSRTREILTKTTVDHMAIIKKYTSGRQEKNPALRMKWMMAMKYPITADKRITEMIPERNEQGQTLWSKMNDAGSDRVMVSPLAVTWWNRNGPMTNTVHYPKIYKTYFERVERLKHGTFGPVHFRNQVKIRRRVDINPGHADLSAKEAQDVIMEVVFPNEVGARILTSESQLTITKEKKEELQDCKISPLMVAYMLERELVRKTRFLPVAGGTSSVYIEVLHLTQGTCWEQMYTPGGEVKNDDVDQSLIIAARNIVRRAAVSADPLASLLEMCHSTQIGGIRMVDILKQNPTEEQAVGICKAAMGLRISSSFSFGGFTFKRTSGSSVKREEEVLTGNLQTLKIRVHEGYEEFTMVGRRATAILRKATRRLIQLIVSGRDEQSIAEAIIVAMVFSQEDCMIKAVRGDLNFVNRANQRLNPMHQLLRHFQKDAKVLFQNWGIEPIDNVMGMIGILPDMTPSTEMSLRGVRVSKMGVDEYSSTERVVVSIDRFLRVRDQRGNVLLSPEEVSETQGTEKLTITYSSSMMWEINGPESVLVNTYQWIIRNWETVKIQWSQNPTMLYNKMEFEPFQSLVPKAIRGQYSGFVRTLFQQMRDVLGTFDTTQIIKLLPFAAAPPKQSRMQFSSLTVNVRGSGMRILVRGNSPVFNYNKTTKRLTILGKDAGTLTEDPDEGTSGVESAVLRGFLILGKEDKRYGPALSINELSNLAKGEKANVLIGQGDVVLVMKRKRDSSILTDSQTATKRIRMAIN"), "")
	p2 := NewSequence("p2", []uint8("MERIKELRNLMSQSRTREILTKTTVDHMAIIKKYTSGRQEKNPALRMKWMMAMKYPITADKRITEMIPERNEQGQTLWSKMNDAGSDRVMVSPLAVTWWNRNGPMTNTVHYPKIYKTYFERVERLKHGTFGPVHFRNQVKIRRRVDINPGHADLSAKEAQDVIMEVVFPNEVGARILTSESQLTITKEKKEELQDCKISPLMVAYMLERELVRKTRFLPVAGGTSSVYIEVLHLTQGTCWEQMYTPGGEVKNDDVDQSLIIAARNIVRRAAVSADPLASLLEMCHSTQIGGIRMVDILKQNPTEEQAVGICKAAMGLRISSSFSFGGFTFKRTSGSSVKREEEVLTGNLQTLKIRVHEGYEEFTMVGRRATAILRKATRRLIQLIVSGRDEQSIAEAIIVAMVFSQEDCMIKAVRGDLNFVNRANQRLNPMHQLLRHFQKDAKVLFQNWGIEPIDNVMGMIGILPDMTPSTEMSLRGVRVSKMGVDEYSSTERVVVSIDRFLRVRDQRGNVLLSPEEVSETQGTEKLTITYSSSMMWEINGPESVLVNTYQWIIRNWETVKIQWSQNPTMLYNKMEFEPFQSLVPKAIRGQYSGFVRTLFQQMRDVLGTFDTTQIIKLLPFAAAPPKQSRMQFSSLTVNVRGSGMRILVRGNSPVFNYNKTTKRLTILGKDAGTLTEDPDEGTSGVESAVLRGFLILGKEDKRYGPALSINELSNLAKGEKANVLIGQGDVVLVMKRKRDSSILTDSQTATKRIRMAIN"), "")
	pwProt := NewPwAligner(p1, p2, ALIGN_ALGO_NW)
	alP, err := pwProt.Alignment()
	if err != nil {
		t.Fatalf("Protein ALIGN_ALGO_NW failed: %v", err)
	}
	if alP.NbSequences() != 2 || pwProt.Identity() < 99.9 {
		t.Fatalf("expected ~100%% protein identity, got %.2f%%", pwProt.Identity())
	}

	// Custom simple match/mismatch scoring
	c1 := NewSequence("c1", []uint8("ACGTACGT"), "")
	c2 := NewSequence("c2", []uint8("ACGTTCGT"), "")
	pwSimple := NewPwAligner(c1, c2, ALIGN_ALGO_NW)
	pwSimple.SetScore(2.0, -3.0)
	pwSimple.SetGapOpenScore(-5.0)
	pwSimple.SetGapExtendScore(-1.0)
	if _, err := pwSimple.Alignment(); err != nil {
		t.Fatalf("Simple score ALIGN_ALGO_NW failed: %v", err)
	}
	// 7 matches * 2.0 + 1 mismatch * (-3.0) = 11.0
	if math.Abs(pwSimple.MaxScore()-11.0) > 1e-6 {
		t.Fatalf("expected simple score 11.0, got %.2f", pwSimple.MaxScore())
	}
}

func TestKmerSetAndIdentityWithOptionalTrim(t *testing.T) {
	// Deterministic pseudo-random 2000bp genome with no repeats
	bases := "ACGT"
	var sb strings.Builder
	state := uint64(42)
	for i := 0; i < 2000; i++ {
		state = state*6364136223846793005 + 1442695040888963407
		sb.WriteByte(bases[(state>>32)&3])
	}
	genome := sb.String()
	sub := genome[600:950] // 350bp partial amplicon (<90% of 2000bp)

	ks := NewKmerSet(sub, 9)
	if ks.Len() == 0 {
		t.Fatalf("expected non-empty k-mer set")
	}
	if c := ks.Containment(genome); c < 0.99 {
		t.Fatalf("expected containment ~1.0, got %.3f", c)
	}

	ident := IdentityWithOptionalTrim(sub, genome, true, DefaultDNAN0GlobalConfig())
	if ident < 99.5 {
		t.Fatalf("expected ~100%% trimmed identity on partial subsequence, got %.2f%%", ident)
	}
}
