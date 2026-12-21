package align

import (
	"math"
	"strings"
)

// CodonAlignConfig configures MACSE-inspired codon-aware global affine-gap
// pairwise alignment of an in-frame reference coding sequence (length divisible
// by 3) against a nucleotide query sequence over BLOSUM62.
type CodonAlignConfig struct {
	GapOpen           float64 // Negative gap-opening score for a 3-nt codon gap (default -10.0)
	GapExtend         float64 // Negative gap-extension score per additional codon (default -1.0)
	FrameshiftPenalty float64 // Negative penalty for a 1-nt or 2-nt frameshift indel (default -25.0)
	StopPenalty       float64 // Extra negative penalty when aligning a sense codon to an internal stop '*' (default -10.0)
	NeutralX          bool    // Score ambiguous/N codons ('X') against any AA as 0 (default true)
	BandExtras        []int   // Extra half-band widths in codons (default {64, 256})
	MaxBandMem        int64   // Max traceback bytes before fallback (default 64 MiB)
}

// DefaultCodonAlignConfig returns recommended codon-aware alignment defaults
// on the BLOSUM62 scale.
func DefaultCodonAlignConfig() CodonAlignConfig {
	return CodonAlignConfig{
		GapOpen:           -10.0,
		GapExtend:         -1.0,
		FrameshiftPenalty: -25.0,
		StopPenalty:       -10.0,
		NeutralX:          true,
		BandExtras:        []int{64, 256},
		MaxBandMem:        64 * 1024 * 1024,
	}
}

// HasFrameshiftOrSplitCodonGap reports whether an already-aligned coding pair
// (where refAligned's ungapped length is a positive multiple of 3) contains:
//   - a partial/frameshifted query codon (1 or 2 gaps mixed with bases inside a 3-nt ref codon),
//   - a query insertion splitting a reference codon (gap in ref between base 0-1 or 1-2), or
//   - a query insertion at a codon boundary whose length is not a multiple of 3.
func HasFrameshiftOrSplitCodonGap(refAligned, queryAligned string) bool {
	if len(refAligned) == 0 || len(refAligned) != len(queryAligned) {
		return false
	}
	refNonGap := 0
	phase := 0
	qGapsInCodon := 0
	insAtBoundary := 0

	for k := 0; k < len(refAligned); k++ {
		rc := refAligned[k]
		qc := queryAligned[k]
		if rc == '-' {
			if phase != 0 {
				// Insertion splitting a reference codon
				return true
			}
			if qc != '-' {
				insAtBoundary++
			}
			continue
		}
		if phase == 0 && insAtBoundary > 0 {
			if insAtBoundary%3 != 0 {
				return true
			}
			insAtBoundary = 0
		}
		refNonGap++
		if qc == '-' {
			qGapsInCodon++
		}
		phase++
		if phase == 3 {
			if qGapsInCodon == 1 || qGapsInCodon == 2 {
				return true
			}
			phase = 0
			qGapsInCodon = 0
		}
	}
	if insAtBoundary%3 != 0 {
		return true
	}
	if refNonGap == 0 || refNonGap%3 != 0 {
		return false
	}
	return false
}

// RefineCDSAlignment checks an extracted coding-sequence alignment pair with
// HasFrameshiftOrSplitCodonGap and, if any frameshift or split-codon gap is
// present, re-aligns the ungapped pair with AlignCodonStrings. If the input
// pair is already cleanly codon-aligned, it is returned unchanged with zero DP cost.
func RefineCDSAlignment(refAligned, queryAligned string, cfg CodonAlignConfig) GlobalAlignResult {
	if !HasFrameshiftOrSplitCodonGap(refAligned, queryAligned) {
		return computeGlobalStats([]byte(refAligned), []byte(queryAligned), 0)
	}
	refUngapped := strings.ReplaceAll(refAligned, "-", "")
	qryUngapped := strings.ReplaceAll(queryAligned, "-", "")
	return AlignCodonStrings(refUngapped, qryUngapped, cfg)
}

func translateCodonBytes(b0, b1, b2 byte) byte {
	var buf [3]byte
	buf[0] = normDNAForCodon(b0)
	buf[1] = normDNAForCodon(b1)
	buf[2] = normDNAForCodon(b2)
	if aa, ok := standardcode[string(buf[:])]; ok {
		return aa
	}
	return 'X'
}

func normDNAForCodon(b byte) byte {
	b = toUpperASCIIByte(b)
	if b == 'U' {
		return 'T'
	}
	return b
}

func codonSubScore(refCodon, qryCodon string, refAA, qryAA byte, isTerminal bool, neutralX bool, stopPenalty float64) float64 {
	// Small nucleotide tie-breaker (+0.1 per matching non-N base) distinguishes
	// synonymous codons and guides gap placement cleanly without overriding BLOSUM62.
	ntTie := 0.0
	for k := 0; k < 3; k++ {
		rc := refCodon[k]
		qc := qryCodon[k]
		if rc == qc && rc != 'N' {
			ntTie += 0.1
		}
	}
	if neutralX && (refAA == 'X' || qryAA == 'X') {
		return ntTie
	}
	ri, okR := prot_to_matrix_pos[refAA]
	if !okR {
		ri = prot_to_matrix_pos['X']
	}
	qi, okQ := prot_to_matrix_pos[qryAA]
	if !okQ {
		qi = prot_to_matrix_pos['X']
	}
	s := blosum62_subst_matrix[ri][qi] + ntTie
	if !isTerminal && refAA != '*' && qryAA == '*' {
		s -= stopPenalty
	}
	return s
}

// bestTwoInThree places 2 query bases against a 3-nt reference codon with 1 gap
// maximizing nucleotide matches, returning the aligned 3-byte query string and match count.
func bestTwoInThree(refCodon string, q0, q1 byte) ([3]byte, int) {
	cands := [3][3]byte{
		{q0, q1, '-'},
		{q0, '-', q1},
		{'-', q0, q1},
	}
	bestIdx := 0
	bestMatches := -1
	for idx, c := range cands {
		m := 0
		for k := 0; k < 3; k++ {
			if c[k] != '-' && c[k] == refCodon[k] {
				m++
			}
		}
		if m > bestMatches {
			bestMatches = m
			bestIdx = idx
		}
	}
	return cands[bestIdx], bestMatches
}

// bestOneInThree places 1 query base against a 3-nt reference codon with 2 gaps
// maximizing nucleotide match, returning the aligned 3-byte query string and match count.
func bestOneInThree(refCodon string, q0 byte) ([3]byte, int) {
	cands := [3][3]byte{
		{q0, '-', '-'},
		{'-', q0, '-'},
		{'-', '-', q0},
	}
	bestIdx := 0
	bestMatches := -1
	for idx, c := range cands {
		m := 0
		for k := 0; k < 3; k++ {
			if c[k] != '-' && c[k] == refCodon[k] {
				m++
			}
		}
		if m > bestMatches {
			bestMatches = m
			bestIdx = idx
		}
	}
	return cands[bestIdx], bestMatches
}

// Traceback operation codes for codon DP:
// Encoded as (prevState << 4) | opCode where prevState in {0=M, 1=D, 2=I}.
const (
	codonOpMatch3 uint8 = 1 // (i-1, j-3) -> (i, j): aligned 3-nt codon
	codonOpDel3   uint8 = 2 // (i-1, j)   -> (i, j): 3-nt deletion in query (state D)
	codonOpIns3   uint8 = 3 // (i, j-3)   -> (i, j): 3-nt insertion in query (state I)
	codonOpFSDel1 uint8 = 4 // (i-1, j-2) -> (i, j): 1-nt deletion in query (2 query nt vs 3 ref nt)
	codonOpFSDel2 uint8 = 5 // (i-1, j-1) -> (i, j): 2-nt deletion in query (1 query nt vs 3 ref nt)
	codonOpFSIns1 uint8 = 6 // (i, j-1)   -> (i, j): 1-nt insertion in query
	codonOpFSIns2 uint8 = 7 // (i, j-2)   -> (i, j): 2-nt insertion in query
)

const (
	codonStateM uint8 = 0
	codonStateD uint8 = 1
	codonStateI uint8 = 2
)

// AlignCodonStrings performs MACSE-inspired codon-aware global affine-gap
// pairwise alignment of an in-frame reference coding sequence (refCDS, length
// divisible by 3) against a nucleotide query sequence (queryCDS).
//
// The dynamic programming formulation is inspired by MACSE (Ranwez et al.,
// 2011, 2018) and classic fixed-frame coding-to-DNA alignment (Zhang, Pearson
// & Miller, 1997). Unlike MACSE's symmetric progressive multiple sequence
// alignment, this is a pairwise banded Gotoh DP with refCDS held strictly in
// frame and queryCDS indexed at the nucleotide level: in-frame 3-nt codons are
// scored with BLOSUM62 (plus a small nucleotide tie-breaker and neutral 'X'
// handling for ambiguous/N codons), complete 3-nt indels pay standard affine
// gap penalties, internal stop codons pay cfg.StopPenalty, and 1-nt/2-nt
// frameshift indels pay cfg.FrameshiftPenalty. If refCDS is empty or not
// divisible by 3, it falls back to AlignGlobalStrings with
// DefaultDNAN0GlobalConfig.
func AlignCodonStrings(refCDS, queryCDS string, cfg CodonAlignConfig) GlobalAlignResult {
	refClean := strings.ToUpper(strings.ReplaceAll(refCDS, "-", ""))
	refClean = strings.ReplaceAll(refClean, "U", "T")
	qryClean := strings.ToUpper(strings.ReplaceAll(queryCDS, "-", ""))
	qryClean = strings.ReplaceAll(qryClean, "U", "T")

	if len(refClean) == 0 || len(refClean)%3 != 0 {
		return AlignGlobalStrings(refClean, qryClean, DefaultDNAN0GlobalConfig())
	}
	if len(qryClean) == 0 {
		mCodons := len(refClean) / 3
		goPen := math.Abs(cfg.GapOpen)
		gePen := math.Abs(cfg.GapExtend)
		if goPen == 0 && gePen == 0 {
			goPen, gePen = 10.0, 1.0
		}
		score := -(goPen + float64(mCodons-1)*gePen)
		return computeGlobalStats([]byte(refClean), repeatASCIIByte('-', len(refClean)), score)
	}

	gapOpen := math.Abs(cfg.GapOpen)
	gapExtend := math.Abs(cfg.GapExtend)
	if gapOpen == 0 && gapExtend == 0 {
		gapOpen, gapExtend = 10.0, 1.0
	}
	fsPen := math.Abs(cfg.FrameshiftPenalty)
	if fsPen == 0 {
		fsPen = 25.0
	}
	stopPen := math.Abs(cfg.StopPenalty)
	extras := cfg.BandExtras
	if len(extras) == 0 {
		extras = []int{64, 256}
	}
	maxMem := cfg.MaxBandMem
	if maxMem <= 0 {
		maxMem = 64 * 1024 * 1024
	}

	M := len(refClean) / 3
	N := len(qryClean)
	refAAs := make([]byte, M)
	for i := 0; i < M; i++ {
		refAAs[i] = translateCodonBytes(refClean[3*i], refClean[3*i+1], refClean[3*i+2])
	}
	// Precompute query AA for every starting nt position j (0..N-3)
	qryAAs := make([]byte, maxIntPair(0, N-2))
	for j := 0; j+2 < N; j++ {
		qryAAs[j] = translateCodonBytes(qryClean[j], qryClean[j+1], qryClean[j+2])
	}

	diff := 3*M - N
	if diff < 0 {
		diff = -diff
	}

	// Try banded DP with progressively wider bands, then unbanded if within MaxBandMem.
	for _, extraCodons := range extras {
		band := diff + 3*extraCodons
		if band >= N {
			band = N
		}
		width := 2*band + 1
		// 3 bytes traceback per cell (M, D, I)
		if int64(M+1)*int64(width)*3 <= maxMem {
			if res, ok := alignCodonBanded(refClean, qryClean, refAAs, qryAAs, M, N, band, gapOpen, gapExtend, fsPen, stopPen, cfg.NeutralX); ok {
				return res
			}
		}
	}

	// Full unbanded codon DP if memory permits
	if int64(M+1)*int64(N+1)*3 <= maxMem {
		if res, ok := alignCodonBanded(refClean, qryClean, refAAs, qryAAs, M, N, N, gapOpen, gapExtend, fsPen, stopPen, cfg.NeutralX); ok {
			return res
		}
	}

	// Extreme length fallback
	fbCfg := DefaultDNAN0GlobalConfig()
	fbCfg.GapOpen = -20.0
	return AlignGlobalStrings(refClean, qryClean, fbCfg)
}

func alignCodonBanded(
	refClean, qryClean string,
	refAAs, qryAAs []byte,
	M, N, band int,
	gapOpen, gapExtend, fsPen, stopPen float64,
	neutralX bool,
) (GlobalAlignResult, bool) {
	width := 2*band + 1
	// For ref codon i, valid query nt positions j satisfy j in [jMin(i), jMax(i)]
	// centered at 3*i.
	jOffset := func(i, j int) int {
		return j - (3*i - band)
	}
	inBand := func(i, j int) bool {
		if j < 0 || j > N {
			return false
		}
		off := j - (3*i - band)
		return off >= 0 && off < width
	}

	tbM := make([]uint8, (M+1)*width)
	tbD := make([]uint8, (M+1)*width)
	tbI := make([]uint8, (M+1)*width)

	prevM := make([]float64, width)
	prevD := make([]float64, width)
	prevI := make([]float64, width)
	currM := make([]float64, width)
	currD := make([]float64, width)
	currI := make([]float64, width)

	initNeg := func(s []float64) {
		for k := range s {
			s[k] = globalNegInf
		}
	}
	initNeg(prevM)
	initNeg(prevD)
	initNeg(prevI)

	// Row i = 0 (no ref codons consumed yet)
	if inBand(0, 0) {
		prevM[jOffset(0, 0)] = 0
	}
	jEnd0 := band
	if jEnd0 > N {
		jEnd0 = N
	}
	for j := 1; j <= jEnd0; j++ {
		off := jOffset(0, j)
		// 3-nt in-frame insertion from (0, j-3)
		if j >= 3 && inBand(0, j-3) {
			pOff := jOffset(0, j-3)
			bestVal := globalNegInf
			bestPrev := codonStateM
			if v := prevM[pOff] - gapOpen; v > bestVal {
				bestVal, bestPrev = v, codonStateM
			}
			if v := prevI[pOff] - gapExtend; v > bestVal {
				bestVal, bestPrev = v, codonStateI
			}
			if bestVal > globalNegInf/2 {
				prevI[off] = bestVal
				tbI[off] = (bestPrev << 4) | codonOpIns3
			}
		}
		// 1-nt / 2-nt frameshift insertions at row 0
		bestVal := globalNegInf
		var bestTB uint8
		if j >= 1 && inBand(0, j-1) {
			pOff := jOffset(0, j-1)
			for st, arr := range [3][]float64{prevM, prevD, prevI} {
				if v := arr[pOff] - fsPen; v > bestVal {
					bestVal = v
					bestTB = (uint8(st) << 4) | codonOpFSIns1
				}
			}
		}
		if j >= 2 && inBand(0, j-2) {
			pOff := jOffset(0, j-2)
			for st, arr := range [3][]float64{prevM, prevD, prevI} {
				if v := arr[pOff] - fsPen; v > bestVal {
					bestVal = v
					bestTB = (uint8(st) << 4) | codonOpFSIns2
				}
			}
		}
		if bestVal > globalNegInf/2 {
			prevM[off] = bestVal
			tbM[off] = bestTB
		}
	}

	// Main DP: i = 1..M (ref codons)
	for i := 1; i <= M; i++ {
		initNeg(currM)
		initNeg(currD)
		initNeg(currI)

		jStart := 3*i - band
		if jStart < 0 {
			jStart = 0
		}
		jEnd := 3*i + band
		if jEnd > N {
			jEnd = N
		}

		refCodon := refClean[3*(i-1) : 3*i]
		refAA := refAAs[i-1]
		isTerm := (i == M)
		rowBase := i * width

		for j := jStart; j <= jEnd; j++ {
			off := jOffset(i, j)

			// 1) State D: 3-nt deletion of ref codon i from (i-1, j)
			if inBand(i-1, j) {
				pOff := jOffset(i-1, j)
				bestVal := globalNegInf
				bestPrev := codonStateM
				if v := prevM[pOff] - gapOpen; v > bestVal {
					bestVal, bestPrev = v, codonStateM
				}
				if v := prevD[pOff] - gapExtend; v > bestVal {
					bestVal, bestPrev = v, codonStateD
				}
				if v := prevI[pOff] - gapOpen; v > bestVal {
					bestVal, bestPrev = v, codonStateI
				}
				if bestVal > globalNegInf/2 {
					currD[off] = bestVal
					tbD[rowBase+off] = (bestPrev << 4) | codonOpDel3
				}
			}

			// 2) State I: 3-nt insertion of query codon from (i, j-3)
			if j >= 3 && inBand(i, j-3) {
				pOff := jOffset(i, j-3)
				bestVal := globalNegInf
				bestPrev := codonStateM
				if v := currM[pOff] - gapOpen; v > bestVal {
					bestVal, bestPrev = v, codonStateM
				}
				if v := currD[pOff] - gapOpen; v > bestVal {
					bestVal, bestPrev = v, codonStateD
				}
				if v := currI[pOff] - gapExtend; v > bestVal {
					bestVal, bestPrev = v, codonStateI
				}
				if bestVal > globalNegInf/2 {
					currI[off] = bestVal
					tbI[rowBase+off] = (bestPrev << 4) | codonOpIns3
				}
			}

			// 3) State M: in-frame codon match OR frameshift transition
			bestM := globalNegInf
			var bestMTB uint8

			// 3a) In-frame 3-nt codon match: (i-1, j-3) -> (i, j)
			if j >= 3 && inBand(i-1, j-3) {
				pOff := jOffset(i-1, j-3)
				qryCodon := qryClean[j-3 : j]
				sub := codonSubScore(refCodon, qryCodon, refAA, qryAAs[j-3], isTerm, neutralX, stopPen)
				if v := prevM[pOff] + sub; v > bestM {
					bestM = v
					bestMTB = (codonStateM << 4) | codonOpMatch3
				}
				if v := prevD[pOff] + sub; v > bestM {
					bestM = v
					bestMTB = (codonStateD << 4) | codonOpMatch3
				}
				if v := prevI[pOff] + sub; v > bestM {
					bestM = v
					bestMTB = (codonStateI << 4) | codonOpMatch3
				}
			}

			// 3b) 1-nt frameshift deletion in query: (i-1, j-2) -> (i, j)
			if j >= 2 && inBand(i-1, j-2) {
				pOff := jOffset(i-1, j-2)
				_, m2 := bestTwoInThree(refCodon, qryClean[j-2], qryClean[j-1])
				sc2 := -fsPen + 0.5*float64(m2)
				if v := prevM[pOff] + sc2; v > bestM {
					bestM = v
					bestMTB = (codonStateM << 4) | codonOpFSDel1
				}
				if v := prevD[pOff] + sc2; v > bestM {
					bestM = v
					bestMTB = (codonStateD << 4) | codonOpFSDel1
				}
				if v := prevI[pOff] + sc2; v > bestM {
					bestM = v
					bestMTB = (codonStateI << 4) | codonOpFSDel1
				}
			}

			// 3c) 2-nt frameshift deletion in query: (i-1, j-1) -> (i, j)
			if j >= 1 && inBand(i-1, j-1) {
				pOff := jOffset(i-1, j-1)
				_, m1 := bestOneInThree(refCodon, qryClean[j-1])
				sc1 := -fsPen + 0.5*float64(m1)
				if v := prevM[pOff] + sc1; v > bestM {
					bestM = v
					bestMTB = (codonStateM << 4) | codonOpFSDel2
				}
				if v := prevD[pOff] + sc1; v > bestM {
					bestM = v
					bestMTB = (codonStateD << 4) | codonOpFSDel2
				}
				if v := prevI[pOff] + sc1; v > bestM {
					bestM = v
					bestMTB = (codonStateI << 4) | codonOpFSDel2
				}
			}

			// 3d) 1-nt frameshift insertion in query: (i, j-1) -> (i, j)
			if j >= 1 && inBand(i, j-1) {
				pOff := jOffset(i, j-1)
				if v := currM[pOff] - fsPen; v > bestM {
					bestM = v
					bestMTB = (codonStateM << 4) | codonOpFSIns1
				}
				if v := currD[pOff] - fsPen; v > bestM {
					bestM = v
					bestMTB = (codonStateD << 4) | codonOpFSIns1
				}
				if v := currI[pOff] - fsPen; v > bestM {
					bestM = v
					bestMTB = (codonStateI << 4) | codonOpFSIns1
				}
			}

			// 3e) 2-nt frameshift insertion in query: (i, j-2) -> (i, j)
			if j >= 2 && inBand(i, j-2) {
				pOff := jOffset(i, j-2)
				if v := currM[pOff] - fsPen; v > bestM {
					bestM = v
					bestMTB = (codonStateM << 4) | codonOpFSIns2
				}
				if v := currD[pOff] - fsPen; v > bestM {
					bestM = v
					bestMTB = (codonStateD << 4) | codonOpFSIns2
				}
				if v := currI[pOff] - fsPen; v > bestM {
					bestM = v
					bestMTB = (codonStateI << 4) | codonOpFSIns2
				}
			}

			if bestM > globalNegInf/2 {
				currM[off] = bestM
				tbM[rowBase+off] = bestMTB
			}
		}

		prevM, currM = currM, prevM
		prevD, currD = currD, prevD
		prevI, currI = currI, prevI
	}

	if !inBand(M, N) {
		return GlobalAlignResult{}, false
	}
	endOff := jOffset(M, N)
	bestScore := prevM[endOff]
	curState := codonStateM
	if prevD[endOff] > bestScore {
		bestScore = prevD[endOff]
		curState = codonStateD
	}
	if prevI[endOff] > bestScore {
		bestScore = prevI[endOff]
		curState = codonStateI
	}
	if bestScore <= globalNegInf/2 {
		return GlobalAlignResult{}, false
	}

	// Traceback
	revA := make([]byte, 0, maxIntPair(len(refClean), N)+32)
	revB := make([]byte, 0, maxIntPair(len(refClean), N)+32)
	i, j := M, N
	hitMargin := false
	isFull := band >= N

	for i > 0 || j > 0 {
		off := jOffset(i, j)
		if !isFull && (off <= 3 || off >= width-4) {
			hitMargin = true
		}
		var code uint8
		switch curState {
		case codonStateM:
			code = tbM[i*width+off]
		case codonStateD:
			code = tbD[i*width+off]
		case codonStateI:
			code = tbI[i*width+off]
		}
		op := code & 0x0F
		prevState := code >> 4
		switch op {
		case codonOpMatch3:
			revA = append(revA, refClean[3*i-1], refClean[3*i-2], refClean[3*i-3])
			revB = append(revB, qryClean[j-1], qryClean[j-2], qryClean[j-3])
			i--
			j -= 3
		case codonOpDel3:
			revA = append(revA, refClean[3*i-1], refClean[3*i-2], refClean[3*i-3])
			revB = append(revB, '-', '-', '-')
			i--
		case codonOpIns3:
			revA = append(revA, '-', '-', '-')
			revB = append(revB, qryClean[j-1], qryClean[j-2], qryClean[j-3])
			j -= 3
		case codonOpFSDel1:
			refCodon := refClean[3*(i-1) : 3*i]
			placed, _ := bestTwoInThree(refCodon, qryClean[j-2], qryClean[j-1])
			revA = append(revA, refCodon[2], refCodon[1], refCodon[0])
			revB = append(revB, placed[2], placed[1], placed[0])
			i--
			j -= 2
		case codonOpFSDel2:
			refCodon := refClean[3*(i-1) : 3*i]
			placed, _ := bestOneInThree(refCodon, qryClean[j-1])
			revA = append(revA, refCodon[2], refCodon[1], refCodon[0])
			revB = append(revB, placed[2], placed[1], placed[0])
			i--
			j -= 1
		case codonOpFSIns1:
			revA = append(revA, '-')
			revB = append(revB, qryClean[j-1])
			j -= 1
		case codonOpFSIns2:
			revA = append(revA, '-', '-')
			revB = append(revB, qryClean[j-1], qryClean[j-2])
			j -= 2
		default:
			return GlobalAlignResult{}, false
		}
		curState = prevState
	}

	if hitMargin && !isFull {
		return GlobalAlignResult{}, false
	}

	// Reverse into forward order
	for l, r := 0, len(revA)-1; l < r; l, r = l+1, r-1 {
		revA[l], revA[r] = revA[r], revA[l]
		revB[l], revB[r] = revB[r], revB[l]
	}
	return computeGlobalStats(revA, revB, bestScore), true
}
