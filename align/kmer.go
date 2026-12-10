package align

import "strings"

// KmerSet stores the unique unambiguous k-mers of a query sequence (excluding any
// k-mer containing 'N') for fast k-mer containment pre-filtering against reference panels.
type KmerSet struct {
	k     int
	kmers map[string]struct{}
}

// NewKmerSet builds the set of unique unambiguous k-mers from seq.
func NewKmerSet(seq string, k int) *KmerSet {
	s := strings.ToUpper(seq)
	if k <= 0 || len(s) < k {
		return &KmerSet{k: k}
	}
	set := make(map[string]struct{}, len(s)-k+1)
	for i := 0; i <= len(s)-k; i++ {
		km := s[i : i+k]
		if !strings.ContainsRune(km, 'N') {
			set[km] = struct{}{}
		}
	}
	return &KmerSet{k: k, kmers: set}
}

// Len returns the number of unique unambiguous k-mers in the set.
func (ks *KmerSet) Len() int {
	if ks == nil {
		return 0
	}
	return len(ks.kmers)
}

// Containment returns the fraction of query k-mers present in ref (in [0, 1]).
func (ks *KmerSet) Containment(ref string) float64 {
	if ks == nil || len(ks.kmers) == 0 || ks.k <= 0 || len(ref) < ks.k {
		return 0
	}
	r := strings.ToUpper(ref)
	seen := make(map[string]struct{}, minIntPair(len(ks.kmers), len(r)))
	hits := 0
	for i := 0; i <= len(r)-ks.k; i++ {
		km := r[i : i+ks.k]
		if _, ok := ks.kmers[km]; ok {
			if _, dup := seen[km]; !dup {
				seen[km] = struct{}{}
				hits++
			}
		}
	}
	return float64(hits) / float64(len(ks.kmers))
}

// IdentityWithOptionalTrim computes global identity (0..100) between query and ref.
// When allowTrim is true and the shorter sequence is <90% of the longer sequence's
// length, it localizes the homologous window in the longer sequence via FindBestWindow
// (11-mer anchor diagonal voting + local Smith-Waterman refinement) and evaluates
// global identity strictly over that window.
func IdentityWithOptionalTrim(query, ref string, allowTrim bool, cfg GlobalAlignConfig) float64 {
	q := strings.ToUpper(query)
	r := strings.ToUpper(ref)
	if len(q) == 0 || len(r) == 0 {
		return 0
	}

	shortSeq, longSeq := q, r
	if len(shortSeq) > len(longSeq) {
		shortSeq, longSeq = longSeq, shortSeq
	}

	if allowTrim && (len(shortSeq)*100)/len(longSeq) < 90 {
		start, end := FindBestWindow(shortSeq, longSeq, 11, cfg)
		if end > start {
			longSeq = longSeq[start:end]
		}
	}

	return AlignGlobalStrings(shortSeq, longSeq, cfg).Identity
}

// FindBestWindow locates the 0-based [start, end) coordinates in longSeq that best
// match shortSeq using unambiguous k-mer anchor diagonal voting (32-bp buckets,
// up-weighting unique anchors and skipping repetitive k-mers), refined with
// affine-gap Smith-Waterman on a padded sub-window (or full Smith-Waterman if
// anchors are sparse).
func FindBestWindow(shortSeq, longSeq string, k int, cfg GlobalAlignConfig) (int, int) {
	if k <= 0 {
		k = 11
	}
	shortUp := strings.ToUpper(shortSeq)
	longUp := strings.ToUpper(longSeq)
	sc := newGlobalScorer(cfg)

	if len(shortUp) >= k && len(longUp) >= k {
		posMap := make(map[string][]int, len(shortUp))
		for i := 0; i <= len(shortUp)-k; i++ {
			kmer := shortUp[i : i+k]
			if strings.ContainsRune(kmer, 'N') {
				continue
			}
			posMap[kmer] = append(posMap[kmer], i)
		}

		longCounts := make(map[string]int, len(longUp))
		for j := 0; j <= len(longUp)-k; j++ {
			km := longUp[j : j+k]
			if _, ok := posMap[km]; ok {
				longCounts[km]++
			}
		}

		diagVotes := make(map[int]int)
		bestDiag := 0
		bestVotes := 0
		for j := 0; j <= len(longUp)-k; j++ {
			kmer := longUp[j : j+k]
			positions, ok := posMap[kmer]
			if !ok {
				continue
			}
			weight := 1
			if len(positions) == 1 && longCounts[kmer] == 1 {
				weight = 4 // strongly prefer unique anchors
			} else if len(positions) > 3 || longCounts[kmer] > 10 {
				continue
			}
			for _, i := range positions {
				bucket := (j - i) / 32
				diagVotes[bucket] += weight
				if diagVotes[bucket] > bestVotes {
					bestVotes = diagVotes[bucket]
					bestDiag = bucket
				}
			}
		}

		if bestVotes >= 3 {
			estOffset := bestDiag * 32
			start := maxIntPair(0, estOffset)
			end := minIntPair(len(longUp), estOffset+len(shortUp))
			pad := minIntPair(200, len(shortUp)/4+50)
			wStart := maxIntPair(0, start-pad)
			wEnd := minIntPair(len(longUp), end+pad)
			if int64(len(shortUp))*int64(wEnd-wStart) <= 16*1024*1024 {
				ls, le := sc.localAlignBounds(shortUp, longUp[wStart:wEnd])
				if le > ls {
					return wStart + ls, wStart + le
				}
			}
			return start, end
		}
	}

	if int64(len(shortUp))*int64(len(longUp)) <= 32*1024*1024 {
		return sc.localAlignBounds(shortUp, longUp)
	}
	return 0, len(longUp)
}

// LocalAlignBounds runs affine-gap Smith-Waterman in O(len(b)) space and returns
// the 0-based [start, end) coordinates on b of the highest-scoring local alignment.
func LocalAlignBounds(a, b string, cfg GlobalAlignConfig) (int, int) {
	sc := newGlobalScorer(cfg)
	return sc.localAlignBounds(strings.ToUpper(a), strings.ToUpper(b))
}

func (sc *globalScorer) localAlignBounds(a, b string) (int, int) {
	m, n := len(a), len(b)
	prevH := make([]float64, n+1)
	prevE := make([]float64, n+1)
	currH := make([]float64, n+1)
	currE := make([]float64, n+1)
	prevStart := make([]int, n+1)
	currStart := make([]int, n+1)

	bestScore := 0.0
	bestStart, bestEnd := 0, n

	for i := 1; i <= m; i++ {
		ac := a[i-1]
		var f float64
		var fStart int
		currH[0] = 0
		currE[0] = 0
		currStart[0] = 0

		for j := 1; j <= n; j++ {
			// Vertical gap (deletion in b)
			eOpen := prevH[j] - sc.gapOpen
			eExt := prevE[j] - sc.gapExtend
			if eOpen >= eExt {
				currE[j] = eOpen
			} else {
				currE[j] = eExt
			}
			if currE[j] < 0 {
				currE[j] = 0
			}

			// Horizontal gap (insertion in b)
			fOpen := currH[j-1] - sc.gapOpen
			fExt := f - sc.gapExtend
			if fOpen >= fExt {
				f = fOpen
				fStart = currStart[j-1]
			} else {
				f = fExt
			}
			if f < 0 {
				f = 0
				fStart = j
			}

			// Match/mismatch
			diag := prevH[j-1] + sc.sub(ac, b[j-1])
			diagStart := prevStart[j-1]
			if prevH[j-1] == 0 {
				diagStart = j - 1
			}

			h := diag
			st := diagStart
			if currE[j] > h {
				h = currE[j]
				st = prevStart[j]
			}
			if f > h {
				h = f
				st = fStart
			}
			if h <= 0 {
				h = 0
				st = j
			}
			currH[j] = h
			currStart[j] = st

			if h > bestScore {
				bestScore = h
				bestStart = st
				bestEnd = j
			}
		}

		prevH, currH = currH, prevH
		prevE, currE = currE, prevE
		prevStart, currStart = currStart, prevStart
	}

	if bestStart < 0 {
		bestStart = 0
	}
	if bestEnd > n {
		bestEnd = n
	}
	return bestStart, bestEnd
}
