package align

import (
	"math"
	"strings"
)

// GlobalAlignConfig configures global affine-gap pairwise alignment
// (banded Gotoh DP with automatic linear-space Myers-Miller fallback).
type GlobalAlignConfig struct {
	GapOpen        float64 // Negative gap-opening score (default -10.0)
	GapExtend      float64 // Negative gap-extension score (default -0.5)
	NeutralN       bool    // For DNA: use EDNAFULL_N0 (N vs any base = 0) instead of EDNAFULL
	Protein        bool    // Use BLOSUM62 amino-acid substitution matrix instead of DNA
	UseSimpleScore bool    // If true, use Match/Mismatch instead of substitution matrix
	Match          float64 // Match score when UseSimpleScore is true
	Mismatch       float64 // Mismatch score when UseSimpleScore is true
	BandExtras     []int   // Extra half-band widths added to |m-n| (default {192, 640})
	MaxBandMem     int64   // Max traceback bytes for banded DP before Myers-Miller fallback (default 64 MiB)
}

// GlobalAlignResult holds the aligned pair and summary statistics from global alignment.
type GlobalAlignResult struct {
	AlignedA   string
	AlignedB   string
	Score      float64
	Matches    int
	Mismatches int
	Gaps       int
	Length     int
	Identity   float64 // Percentage 0..100 (Matches / Length * 100)
}

// DefaultDNAGlobalConfig returns standard EMBOSS EDNAFULL global alignment defaults
// (gapopen=-10.0, gapextend=-0.5).
func DefaultDNAGlobalConfig() GlobalAlignConfig {
	return GlobalAlignConfig{
		GapOpen:    -10.0,
		GapExtend:  -0.5,
		NeutralN:   false,
		BandExtras: []int{192, 640},
		MaxBandMem: 64 * 1024 * 1024,
	}
}

// DefaultDNAN0GlobalConfig returns EMBOSS EDNAFULL_N0 global alignment defaults
// where N against any nucleotide scores 0 (preventing spurious gaps across masked stretches).
func DefaultDNAN0GlobalConfig() GlobalAlignConfig {
	cfg := DefaultDNAGlobalConfig()
	cfg.NeutralN = true
	return cfg
}

// DefaultProteinGlobalConfig returns EMBOSS BLOSUM62 global alignment defaults.
func DefaultProteinGlobalConfig() GlobalAlignConfig {
	return GlobalAlignConfig{
		GapOpen:    -10.0,
		GapExtend:  -0.5,
		Protein:    true,
		BandExtras: []int{192, 640},
		MaxBandMem: 64 * 1024 * 1024,
	}
}

const globalNegInf = -1e15

type globalScorer struct {
	gapOpen    float64 // positive penalty magnitude (e.g. +10.0)
	gapExtend  float64 // positive penalty magnitude (e.g. +0.5)
	gapFirst   float64 // gapOpen - gapExtend (e.g. +9.5); gap of length k costs gapFirst + k*gapExtend
	useSimple  bool
	match      float64
	mismatch   float64
	charIdx    [256]uint8
	subMatrix  [][]float64
	bandExtras []int
	maxBandMem int64
}

func newGlobalScorer(cfg GlobalAlignConfig) globalScorer {
	goScore := cfg.GapOpen
	geScore := cfg.GapExtend
	if goScore == 0 && geScore == 0 {
		goScore = -10.0
		geScore = -0.5
	}
	// Accept negative scores (goalign convention) or positive penalty magnitudes seamlessly
	gapOpen := math.Abs(goScore)
	gapExtend := math.Abs(geScore)

	extras := cfg.BandExtras
	if len(extras) == 0 {
		extras = []int{192, 640}
	}
	maxMem := cfg.MaxBandMem
	if maxMem <= 0 {
		maxMem = 64 * 1024 * 1024
	}

	sc := globalScorer{
		gapOpen:    gapOpen,
		gapExtend:  gapExtend,
		gapFirst:   gapOpen - gapExtend,
		useSimple:  cfg.UseSimpleScore,
		match:      cfg.Match,
		mismatch:   cfg.Mismatch,
		bandExtras: extras,
		maxBandMem: maxMem,
	}

	if !cfg.UseSimpleScore {
		if cfg.Protein {
			sc.subMatrix = blosum62_subst_matrix
			for i := range sc.charIdx {
				sc.charIdx[i] = uint8(prot_to_matrix_pos['X'])
			}
			for ch, idx := range prot_to_matrix_pos {
				sc.charIdx[ch] = uint8(idx)
				if ch >= 'A' && ch <= 'Z' {
					sc.charIdx[ch+('a'-'A')] = uint8(idx)
				}
			}
		} else {
			if cfg.NeutralN {
				sc.subMatrix = dnafull_n0_subst_matrix
			} else {
				sc.subMatrix = dnafull_subst_matrix
			}
			for i := range sc.charIdx {
				sc.charIdx[i] = uint8(dna_to_matrix_pos['N'])
			}
			for ch, idx := range dna_to_matrix_pos {
				sc.charIdx[ch] = uint8(idx)
				if ch >= 'A' && ch <= 'Z' {
					sc.charIdx[ch+('a'-'A')] = uint8(idx)
				}
			}
		}
	}
	return sc
}

func (sc *globalScorer) sub(a, b byte) float64 {
	if sc.useSimple {
		if toUpperASCIIByte(a) == toUpperASCIIByte(b) {
			return sc.match
		}
		return sc.mismatch
	}
	return sc.subMatrix[sc.charIdx[a]][sc.charIdx[b]]
}

// AlignGlobalStrings performs optimal global affine-gap pairwise alignment on two
// raw sequence strings. It first attempts banded Gotoh DP around |len(a)-len(b)|
// and automatically falls back to exact O(min(m,n))-space Myers-Miller
// divide-and-conquer alignment if the traceback approaches the band boundary or
// exceeds MaxBandMem.
func AlignGlobalStrings(seqA, seqB string, cfg GlobalAlignConfig) GlobalAlignResult {
	sc := newGlobalScorer(cfg)
	a := strings.ToUpper(seqA)
	b := strings.ToUpper(seqB)
	m, n := len(a), len(b)

	if m == 0 && n == 0 {
		return GlobalAlignResult{}
	}
	if m == 0 {
		return computeGlobalStats(repeatASCIIByte('-', n), []byte(b), -(sc.gapFirst + float64(n)*sc.gapExtend))
	}
	if n == 0 {
		return computeGlobalStats([]byte(a), repeatASCIIByte('-', m), -(sc.gapFirst + float64(m)*sc.gapExtend))
	}

	diff := m - n
	if diff < 0 {
		diff = -diff
	}

	for _, extra := range sc.bandExtras {
		band := diff + extra
		if int64(m+1)*int64(2*band+1) <= sc.maxBandMem {
			if res, ok := sc.alignBanded(a, b, band); ok {
				return res
			}
		}
	}

	outA := make([]byte, 0, maxIntPair(m, n)+64)
	outB := make([]byte, 0, maxIntPair(m, n)+64)
	score := sc.myersMiller(a, b, false, false, &outA, &outB)
	return computeGlobalStats(outA, outB, score)
}

// alignGlobal implements ALIGN_ALGO_NW on *pwaligner so NewPwAligner(seq1, seq2, ALIGN_ALGO_NW)
// satisfies the full PairwiseAligner interface.
func (a *pwaligner) alignGlobal() {
	cfg := GlobalAlignConfig{
		GapOpen:        a.gapopen,
		GapExtend:      a.gapextend,
		NeutralN:       a.neutralN,
		Protein:        a.isProtein,
		UseSimpleScore: a.submatrix == nil,
		Match:          a.match,
		Mismatch:       a.mismatch,
		BandExtras:     []int{192, 640},
		MaxBandMem:     64 * 1024 * 1024,
	}

	res := AlignGlobalStrings(a.seq1.Sequence(), a.seq2.Sequence(), cfg)

	a.seq1ali = []uint8(res.AlignedA)
	a.seq2ali = []uint8(res.AlignedB)
	a.alistr = make([]uint8, res.Length)
	for i := 0; i < res.Length; i++ {
		c1, c2 := a.seq1ali[i], a.seq2ali[i]
		if c1 == '-' || c2 == '-' {
			a.alistr[i] = ' '
		} else if c1 == c2 {
			a.alistr[i] = '|'
		} else {
			a.alistr[i] = '.'
		}
	}
	a.maxscore = res.Score
	a.nbmatches = res.Matches
	a.nbmismatches = res.Mismatches
	a.nbgaps = res.Gaps
	a.length = res.Length
	a.start1 = 0
	a.start2 = 0
	if a.seq1.Length() > 0 {
		a.end1 = a.seq1.Length() - 1
	}
	if a.seq2.Length() > 0 {
		a.end2 = a.seq2.Length() - 1
	}
}

// alignBanded runs affine-gap Gotoh DP restricted to diagonals |j - i| <= band.
// Returns (result, true) only if the optimal traceback stays strictly inside the band.
func (sc *globalScorer) alignBanded(a, b string, band int) (GlobalAlignResult, bool) {
	m, n := len(a), len(b)
	width := 2*band + 1

	tb := make([]uint8, (m+1)*width)
	prevM := make([]float64, width)
	prevIx := make([]float64, width)
	prevIy := make([]float64, width)
	currM := make([]float64, width)
	currIx := make([]float64, width)
	currIy := make([]float64, width)

	for k := 0; k < width; k++ {
		prevM[k] = globalNegInf
		prevIx[k] = globalNegInf
		prevIy[k] = globalNegInf
	}

	prevM[band] = 0
	for j := 1; j <= minIntPair(n, band); j++ {
		k := j + band
		prevIy[k] = -(sc.gapFirst + float64(j)*sc.gapExtend)
		if j > 1 {
			tb[k] = 1 << 3
		}
	}

	for i := 1; i <= m; i++ {
		jLo := maxIntPair(0, i-band)
		jHi := minIntPair(n, i+band)
		rowOff := i * width
		ac := a[i-1]

		for k := 0; k < width; k++ {
			currM[k] = globalNegInf
			currIx[k] = globalNegInf
			currIy[k] = globalNegInf
		}

		for j := jLo; j <= jHi; j++ {
			k := j - i + band
			var cellTB uint8

			if j == 0 {
				currIx[k] = -(sc.gapFirst + float64(i)*sc.gapExtend)
				if i > 1 {
					cellTB |= 1 << 2
				}
				tb[rowOff+k] = cellTB
				continue
			}

			// Ix(i, j): gap in B
			if k+1 < width {
				openScore := prevM[k+1] - sc.gapOpen
				extScore := prevIx[k+1] - sc.gapExtend
				if extScore >= openScore {
					currIx[k] = extScore
					cellTB |= 1 << 2
				} else {
					currIx[k] = openScore
				}
			}

			// Iy(i, j): gap in A
			if k-1 >= 0 {
				openScore := currM[k-1] - sc.gapOpen
				extScore := currIy[k-1] - sc.gapExtend
				if extScore >= openScore {
					currIy[k] = extScore
					cellTB |= 1 << 3
				} else {
					currIy[k] = openScore
				}
			}

			// M(i, j): match/mismatch
			sub := sc.sub(ac, b[j-1])
			bestPrev := prevM[k]
			var mFrom uint8
			if prevIx[k] > bestPrev {
				bestPrev = prevIx[k]
				mFrom = 1
			}
			if prevIy[k] > bestPrev {
				bestPrev = prevIy[k]
				mFrom = 2
			}
			if bestPrev > globalNegInf/2 {
				currM[k] = bestPrev + sub
			}
			cellTB |= mFrom
			tb[rowOff+k] = cellTB
		}

		prevM, currM = currM, prevM
		prevIx, currIx = currIx, prevIx
		prevIy, currIy = currIy, prevIy
	}

	endK := n - m + band
	if endK < 0 || endK >= width {
		return GlobalAlignResult{}, false
	}

	bestScore := prevM[endK]
	state := uint8(0)
	if prevIx[endK] > bestScore {
		bestScore = prevIx[endK]
		state = 1
	}
	if prevIy[endK] > bestScore {
		bestScore = prevIy[endK]
		state = 2
	}
	if bestScore <= globalNegInf/2 {
		return GlobalAlignResult{}, false
	}

	alnA := make([]byte, 0, maxIntPair(m, n)+32)
	alnB := make([]byte, 0, maxIntPair(m, n)+32)
	i, j := m, n
	for i > 0 || j > 0 {
		k := j - i + band
		if (k <= 1 && i-band > 0) || (k >= width-2 && i+band < n) {
			return GlobalAlignResult{}, false
		}
		cellTB := tb[i*width+k]
		switch state {
		case 0:
			alnA = append(alnA, a[i-1])
			alnB = append(alnB, b[j-1])
			state = cellTB & 0x3
			i--
			j--
		case 1:
			alnA = append(alnA, a[i-1])
			alnB = append(alnB, '-')
			if (cellTB & (1 << 2)) != 0 {
				state = 1
			} else {
				state = 0
			}
			i--
		case 2:
			alnA = append(alnA, '-')
			alnB = append(alnB, b[j-1])
			if (cellTB & (1 << 3)) != 0 {
				state = 2
			} else {
				state = 0
			}
			j--
		}
	}

	reverseASCIIBytes(alnA)
	reverseASCIIBytes(alnB)
	return computeGlobalStats(alnA, alnB, bestScore), true
}

// myersMiller implements exact linear-space Myers-Miller (1988) global affine-gap alignment.
func (sc *globalScorer) myersMiller(a, b string, tbTop, tbBot bool, outA, outB *[]byte) float64 {
	m, n := len(a), len(b)

	if n == 0 {
		if m > 0 {
			*outA = append(*outA, a...)
			*outB = append(*outB, repeatASCIIByte('-', m)...)
			if tbTop || tbBot {
				return -float64(m) * sc.gapExtend
			}
			return -(sc.gapFirst + float64(m)*sc.gapExtend)
		}
		return 0
	}
	if m == 0 {
		*outA = append(*outA, repeatASCIIByte('-', n)...)
		*outB = append(*outB, b...)
		return -(sc.gapFirst + float64(n)*sc.gapExtend)
	}
	if m == 1 {
		best := globalNegInf
		bestK := -1
		for k := 0; k < n; k++ {
			s := sc.sub(a[0], b[k])
			if k > 0 {
				s -= sc.gapFirst + float64(k)*sc.gapExtend
			}
			if n-1-k > 0 {
				s -= sc.gapFirst + float64(n-1-k)*sc.gapExtend
			}
			if s > best {
				best = s
				bestK = k
			}
		}
		gapA := sc.gapOpen
		if tbTop || tbBot {
			gapA = sc.gapExtend
		}
		gapBoth := -gapA - (sc.gapFirst + float64(n)*sc.gapExtend)
		if gapBoth > best {
			*outA = append(*outA, a[0])
			*outB = append(*outB, '-')
			*outA = append(*outA, repeatASCIIByte('-', n)...)
			*outB = append(*outB, b...)
			return gapBoth
		}
		for k := 0; k < bestK; k++ {
			*outA = append(*outA, '-')
			*outB = append(*outB, b[k])
		}
		*outA = append(*outA, a[0])
		*outB = append(*outB, b[bestK])
		for k := bestK + 1; k < n; k++ {
			*outA = append(*outA, '-')
			*outB = append(*outB, b[k])
		}
		return best
	}

	mid := m / 2
	ccF, ddF := sc.forwardScore(a[:mid], b, tbTop)
	ccR, ddR := sc.backwardScore(a[mid:], b, tbBot)

	bestScore := globalNegInf
	bestJ := 0
	bestType := 1
	for j := 0; j <= n; j++ {
		s1 := ccF[j] + ccR[j]
		if s1 > bestScore {
			bestScore = s1
			bestJ = j
			bestType = 1
		}
		s2 := ddF[j] + ddR[j] + sc.gapFirst
		if s2 > bestScore {
			bestScore = s2
			bestJ = j
			bestType = 2
		}
	}

	if bestType == 1 {
		sc.myersMiller(a[:mid], b[:bestJ], tbTop, false, outA, outB)
		sc.myersMiller(a[mid:], b[bestJ:], false, tbBot, outA, outB)
	} else {
		sc.myersMiller(a[:mid-1], b[:bestJ], tbTop, true, outA, outB)
		*outA = append(*outA, a[mid-1], a[mid])
		*outB = append(*outB, '-', '-')
		sc.myersMiller(a[mid+1:], b[bestJ:], true, tbBot, outA, outB)
	}
	return bestScore
}

func (sc *globalScorer) forwardScore(a, b string, tbTop bool) (cc, dd []float64) {
	m, n := len(a), len(b)
	cc = make([]float64, n+1)
	dd = make([]float64, n+1)

	cc[0] = 0
	dd[0] = globalNegInf
	t := sc.gapFirst
	for j := 1; j <= n; j++ {
		t += sc.gapExtend
		cc[j] = -t
		dd[j] = globalNegInf
	}

	topOpen := sc.gapFirst
	if tbTop {
		topOpen = 0
	}

	t = topOpen
	for i := 1; i <= m; i++ {
		s := cc[0]
		t += sc.gapExtend
		c := -t
		cc[0] = c
		dd[0] = c
		e := globalNegInf
		ac := a[i-1]

		for j := 1; j <= n; j++ {
			eOpen := c - sc.gapOpen
			eExt := e - sc.gapExtend
			if eOpen > eExt {
				e = eOpen
			} else {
				e = eExt
			}

			dOpen := cc[j] - sc.gapOpen
			dExt := dd[j] - sc.gapExtend
			if dOpen > dExt {
				dd[j] = dOpen
			} else {
				dd[j] = dExt
			}

			c = s + sc.sub(ac, b[j-1])
			if e > c {
				c = e
			}
			if dd[j] > c {
				c = dd[j]
			}
			s = cc[j]
			cc[j] = c
		}
	}
	return cc, dd
}

func (sc *globalScorer) backwardScore(a, b string, tbBot bool) (cc, dd []float64) {
	ra := reverseASCIIString(a)
	rb := reverseASCIIString(b)
	ccR, ddR := sc.forwardScore(ra, rb, tbBot)
	n := len(b)
	cc = make([]float64, n+1)
	dd = make([]float64, n+1)
	for j := 0; j <= n; j++ {
		cc[j] = ccR[n-j]
		dd[j] = ddR[n-j]
	}
	return cc, dd
}

func computeGlobalStats(alnA, alnB []byte, score float64) GlobalAlignResult {
	matches, mismatches, gaps := 0, 0, 0
	for i := 0; i < len(alnA); i++ {
		a := alnA[i]
		b := alnB[i]
		if a == '-' || b == '-' {
			gaps++
		} else if toUpperASCIIByte(a) == toUpperASCIIByte(b) {
			matches++
		} else {
			mismatches++
		}
	}
	ident := 0.0
	if len(alnA) > 0 {
		ident = 100.0 * float64(matches) / float64(len(alnA))
	}
	return GlobalAlignResult{
		AlignedA:   string(alnA),
		AlignedB:   string(alnB),
		Score:      score,
		Matches:    matches,
		Mismatches: mismatches,
		Gaps:       gaps,
		Length:     len(alnA),
		Identity:   ident,
	}
}

func toUpperASCIIByte(b byte) byte {
	if b >= 'a' && b <= 'z' {
		return b - ('a' - 'A')
	}
	return b
}

func repeatASCIIByte(c byte, n int) []byte {
	b := make([]byte, n)
	for i := range b {
		b[i] = c
	}
	return b
}

func reverseASCIIBytes(s []byte) {
	for i, j := 0, len(s)-1; i < j; i, j = i+1, j-1 {
		s[i], s[j] = s[j], s[i]
	}
}

func reverseASCIIString(s string) string {
	b := []byte(s)
	reverseASCIIBytes(b)
	return string(b)
}

func minIntPair(a, b int) int {
	if a < b {
		return a
	}
	return b
}

func maxIntPair(a, b int) int {
	if a > b {
		return a
	}
	return b
}
