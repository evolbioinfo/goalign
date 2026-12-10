package cmd

import (
	"fmt"

	"github.com/evolbioinfo/goalign/align"
	"github.com/evolbioinfo/goalign/io"
	"github.com/evolbioinfo/goalign/io/utils"
	"github.com/spf13/cobra"
)

var nwOutput string
var nwLog string
var nwGapOpen, nwGapExtend float64
var nwMatch, nwMismatch float64
var nwNeutralN bool

// nwCmd represents the global Needleman-Wunsch / Gotoh pairwise alignment command.
var nwCmd = &cobra.Command{
	Use:   "nw",
	Short: "Aligns 2 sequences globally using affine-gap Needleman-Wunsch (banded Gotoh / Myers-Miller)",
	Long: `Aligns 2 sequences globally using affine-gap Needleman-Wunsch (Gotoh) algorithm,
accelerated with banded dynamic programming and an exact linear-space Myers-Miller fallback.

Input : Fasta file containing 2 sequences
Output: Aligned file (format depending on format options)

If neither --match nor --mismatch are specified, then match and mismatch scores
are taken from BLOSUM62 or EDNAFULL substitution matrices (taken from EMBOSS)
depending on the input sequences alphabets. With --neutral-n, nucleotide N scores
0 against any base (EDNAFULL_N0) to avoid opening spurious gaps across masked regions.

Score for opening a gap is specified by --gap-open and score for extending a gap is
specified by --gap-extend (they should be negative).
`,
	RunE: func(cmd *cobra.Command, args []string) (err error) {
		var seqs align.SeqBag
		var al align.Alignment
		var seq1, seq2 align.Sequence
		var ok bool
		var f, log utils.StringWriterCloser

		if f, err = utils.OpenWriteFile(nwOutput); err != nil {
			io.LogError(err)
			return
		}
		defer utils.CloseWriteFile(f, nwOutput)

		if nwLog != "none" {
			if log, err = utils.OpenWriteFile(nwLog); err != nil {
				io.LogError(err)
				return
			}
			defer utils.CloseWriteFile(log, nwLog)
		}

		if seqs, err = readsequences(infile); err != nil {
			io.LogError(err)
			return
		}

		if seqs.NbSequences() != 2 {
			err = fmt.Errorf("fasta file must contain 2 sequences to align")
			io.LogError(err)
			return
		}

		if seq1, ok = seqs.Sequence(0); !ok {
			io.LogError(fmt.Errorf("sequence 0 is not present in the seqbag"))
			return
		}
		if seq2, ok = seqs.Sequence(1); !ok {
			io.LogError(fmt.Errorf("sequence 1 is not present in the seqbag"))
			return
		}

		aligner := align.NewPwAligner(seq1, seq2, align.ALIGN_ALGO_NW)
		aligner.SetGapOpenScore(nwGapOpen)
		aligner.SetGapExtendScore(nwGapExtend)
		aligner.SetNeutralN(nwNeutralN)

		if cmd.Flags().Changed("mismatch") || cmd.Flags().Changed("match") {
			aligner.SetScore(nwMatch, nwMismatch)
		}

		if al, err = aligner.Alignment(); err != nil {
			io.LogError(err)
			return
		}
		writeAlign(al, f)

		if log != nil {
			start1, start2 := aligner.AlignStarts()
			end1, end2 := aligner.AlignEnds()
			fmt.Fprintf(log, "Query Start,End: %d,%d\n", start1, end1)
			fmt.Fprintf(log, "Subject Start,End: %d,%d\n", start2, end2)
			fmt.Fprintf(log, "Align length: %d\n", aligner.Length())
			fmt.Fprintf(log, "Align Score: %.2f\n", aligner.MaxScore())
			fmt.Fprintf(log, "Align Identity: %.2f%%\n", aligner.Identity())
			fmt.Fprintf(log, "Align Matches: %d\n", aligner.NbMatches())
			fmt.Fprintf(log, "Align Mismatches: %d\n", aligner.NbMisMatches())
			fmt.Fprintf(log, "Align Gaps: %d\n", aligner.NbGaps())
			fmt.Fprintf(log, "Alignment:\n%s\n", aligner.AlignmentStr())
		}

		return
	},
}

func init() {
	RootCmd.AddCommand(nwCmd)
	nwCmd.PersistentFlags().StringVarP(&nwOutput, "output", "o", "stdout", "Alignment output file")
	nwCmd.PersistentFlags().StringVarP(&nwLog, "log", "l", "none", "Alignment log file")
	nwCmd.PersistentFlags().Float64Var(&nwGapOpen, "gap-open", -10.0, "Score for opening a gap")
	nwCmd.PersistentFlags().Float64Var(&nwGapExtend, "gap-extend", -0.5, "Score for extending a gap")
	nwCmd.PersistentFlags().Float64Var(&nwMatch, "match", 1.0, "Score for a match (if omitted, uses substitution matrix)")
	nwCmd.PersistentFlags().Float64Var(&nwMismatch, "mismatch", -1.0, "Score for a mismatch (if omitted, uses substitution matrix)")
	nwCmd.PersistentFlags().BoolVar(&nwNeutralN, "neutral-n", false, "Use EDNAFULL_N0 scoring for DNA (N vs any base = 0)")
}
