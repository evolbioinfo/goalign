# Goalign: toolkit and api for alignment manipulation

## API

### Needleman-Wunsch / Gotoh (Global Pairwise Alignment)

#### Using `PwAligner` with `align.ALIGN_ALGO_NW`

```go
package main

import (
	"fmt"

	"github.com/evolbioinfo/goalign/align"
	"github.com/evolbioinfo/goalign/io/fasta"
)

func main() {
	seq1 := align.NewSequence("seq1", []uint8("ACGTACGTACGTTTTACGTACGTACGT"), "")
	seq2 := align.NewSequence("seq2", []uint8("ACGTACGTACGNNNNACGTACGTACGT"), "")
	aligner := align.NewPwAligner(seq1, seq2, align.ALIGN_ALGO_NW)
	aligner.SetGapOpenScore(-10.0)
	aligner.SetGapExtendScore(-0.5)
	aligner.SetNeutralN(true)
	if al, err := aligner.Alignment(); err != nil {
		panic(err)
	} else {
		fmt.Printf("Score: %.2f, Identity: %.2f%%\n", aligner.MaxScore(), aligner.Identity())
		fmt.Println(fasta.WriteAlignment(al))
	}
}
```

#### Fast string-level global alignment and k-mer pre-filtering / window localization

For high-throughput pipelines (such as screening a query against a reference panel or aligning partial sequences to full-length references), the `align` package also exposes direct string-level helpers:

* `align.AlignGlobalStrings(seqA, seqB, cfg)`: banded affine-gap Gotoh global alignment with automatic linear-space Myers-Miller fallback (`DefaultDNAGlobalConfig()`, `DefaultDNAN0GlobalConfig()`, `DefaultProteinGlobalConfig()`).
* `align.NewKmerSet(seq, k)` & `(*KmerSet).Containment(ref)`: unambiguous k-mer containment fraction in `[0, 1]` for fast reference pre-filtering.
* `align.FindBestWindow(shortSeq, longSeq, k, cfg)` & `align.IdentityWithOptionalTrim(query, ref, allowTrim, cfg)`: k-mer anchor diagonal voting with local Smith-Waterman refinement to localize a partial query inside a longer reference before computing global identity.

```go
package main

import (
	"fmt"

	"github.com/evolbioinfo/goalign/align"
)

func main() {
	ref := "ATGCTAGCTAGCTGATCGATCGATCGTAGCTAGCTAGCATCGATCGATCGATCGATCGTAGCTAGCTAGC"
	partial := "GATCGATCGATCGTAGCTAGCTAGCATCGATC"

	// 1. Fast k-mer containment pre-filter
	ks := align.NewKmerSet(partial, 11)
	fmt.Printf("11-mer containment: %.2f\n", ks.Containment(ref))

	// 2. Banded global alignment with EDNAFULL_N0 scoring
	cfg := align.DefaultDNAN0GlobalConfig()
	res := align.AlignGlobalStrings("ACGTACGTACGTTTTACGTACGTACGT", "ACGTACGTACGNNNNACGTACGTACGT", cfg)
	fmt.Printf("Global score: %.2f, identity: %.2f%%, gaps: %d\n", res.Score, res.Identity, res.Gaps)

	// 3. Partial-vs-full identity with automatic k-mer + local window trimming
	start, end := align.FindBestWindow(partial, ref, 11, cfg)
	id := align.IdentityWithOptionalTrim(partial, ref, true, cfg)
	fmt.Printf("Best window in ref: [%d, %d), trimmed identity: %.2f%%\n", start, end, id)
}
```
