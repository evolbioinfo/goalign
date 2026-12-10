# Goalign: toolkit and api for alignment manipulation

## Commands

### nw
Aligns 2 sequences globally using affine-gap Needleman-Wunsch (Gotoh) algorithm,
accelerated with banded dynamic programming and an exact linear-space Myers-Miller fallback.

Input : Fasta file containing 2 sequences
Output: Aligned file (format depending on format options)

If neither `--match` nor `--mismatch` are specified, then match and mismatch scores
are taken from BLOSUM62 or EDNAFULL substitution matrices (taken from EMBOSS)
depending on the input sequences alphabets. With `--neutral-n`, nucleotide `N` scores
`0` against any base (`EDNAFULL_N0`) to avoid opening spurious gaps across masked regions.

Score for opening a gap is specified by `--gap-open` and score for extending a gap is
specified by `--gap-extend` (they should be negative).

Input file must be a fasta file containing 2 sequences. Output format may be specified
by formatting options (`-p`, `-x`, etc.).

#### Usage
```
Usage:
  goalign nw [flags]

Flags:
      --gap-extend float   Score for extending a gap (default -0.5)
      --gap-open float     Score for opening a gap (default -10)
  -h, --help               help for nw
  -l, --log string         Alignment log file (default "none")
      --match float        Score for a match (if omitted, uses substitution matrix) (default 1)
      --mismatch float     Score for a mismatch (if omitted, uses substitution matrix) (default -1)
      --neutral-n          Use EDNAFULL_N0 scoring for DNA (N vs any base = 0)
  -o, --output string      Alignment output file (default "stdout")

Global Flags:
  -i, --align string           Alignment input file (default "stdin")
      --alphabet string        Alignment/Sequences alphabet: auto (default), aa, or nt (default "auto")
      --auto-detect            Auto detects input format (overrides -p, -x and -u)
  -u, --clustal                Alignment is in clustal? default fasta
      --ignore-identical int   Ignore duplicated sequences that have the same name and potentially have same sequences, 0 : Does not ignore anything, 1: Ignore sequences having the same name (keep the first one whatever their sequence), 2: Ignore sequences having the same name and the same sequence
      --input-strict           Strict phylip input format (only used with -p)
  -x, --nexus                  Alignment is in nexus? default fasta
      --no-block               Write Phylip sequences without space separated blocks (only used with -p)
      --one-line               Write Phylip sequences on 1 line (only used with -p)
      --output-strict          Strict phylip output format (only used with -p)
  -p, --phylip                 Alignment is in phylip? default fasta
      --seed int               Random Seed: -1 = nano seconds since 1970/01/01 00:00:00 (default -1)
  -k, --stockholm              Alignment is in stockholm? default fasta
  -t, --threads int            Number of threads (default 1)
```

#### Examples

##### Global alignment with default EDNAFULL scoring

`seqs.fa`
```
>nt1
CTGGGGTTTAACCAGCCATGCCAGTGCAGGTTTAAGAACCGATCCGTACTCTGGGTTACTGATGAAGGATGGGCCGTATC
GCCCCCTTGCGACGTTTCCA
>nt2
TATTATCGTATCGTTTGCATAGACCCGTTATGCCAGCAGATACAGCGTCACAAACTTAGGCTGTAGGGCGTTAGCGGCGC
TCCATGTTTAGACTCACGCC
```

```
goalign nw -i seqs.fa
```

should give:
```
>nt1
-----------CTGGGGTTT-----AACCAGCCATGCCAGTGCAGGTTTAAGAACCGATCCGT-----ACTCTGGGT-TA
CTGATGAAGGATGGGCCGTATCGCCCCCTTGCG----ACGTTT---------CCA
>nt2
TATTATCGTATC----GTTTGCATAGACCCGTTATGCCA--GCAGAT------ACAG---CGTCACAAACTTAGGCTGTA
------------GGGCGTTAGCG-------GCGCTCCATGTTTAGACTCACGCC-
```

##### Aligning across masked (`N`) regions with `--neutral-n` and alignment log

`masked.fa`
```
>ref
ACGTACGTACGTTTTACGTACGTACGT
>qry
ACGTACGTACGNNNNACGTACGTACGT
```

```
goalign nw -i masked.fa --neutral-n -l align.log
```

produces on stdout:
```
>ref
ACGTACGTACGTTTTACGTACGTACGT
>qry
ACGTACGTACGNNNNACGTACGTACGT
```

and writes summary statistics (`Align Score`, `Align Identity`, matches, mismatches, gaps) to `align.log`.
