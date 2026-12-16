# Imputation using Machine Learning


!!! danger "Disclaimer"
    This Imputation using Machine Learning (ML) section is a work in progress. 
    It is not yet complete and may contain inaccuracies or incomplete 
    information. 


In this document, we will discuss the steps needed to build PS4G files 
using the full assemblies and then to perform Machine Learning Based 
imputation using the PHG:

1. Run ropebwt3 indexing by full length chromosomes
2. Build Splines for the assemblies
3. Align Reads against the Index
4. Create a PS4G file from ropebwt3 BED data
5. Run ML Model - *Future Work*

!!! note
    The steps detailed in this document build on the materials from
    the "[Building and Loading](build_and_load.md)" documentation.
    Please review this if you have not worked with the PHG before!


## Quick start

* Run ropebwt3 indexing by full length chromosomes:
  ```shell
  phg rope-bwt-chr-index \
      --keyfile /my/keyfile.txt \
      --output-dir /my/phgIndex/ \
      --index-file-prefix phg_index \
      --threads 20
  ```
  
* Build Splines for the assemblies:
  ```shell
  phg build-spline-knots \
      --vcf-dir /my/vcfs \
      --vcf-type gvcf \
      --output-dir /my/spline_output_dir \
      --min-indel-length 10 \
      --num-bps-per-knot 50000 \
      --contig-list chr1,chr2,chr3
  ```

  !!! note "Getting gVCF files without reference ranges"
      When not using reference ranges (skipping `phg create-ranges`), you cannot
      run the standard `phg create-ref-vcf` and `phg create-maf-vcf` commands.
      Instead, you can convert MAF alignment files directly to gVCF format using
      the `maf-to-gvcf-converter` command from [biokotlin-tools](https://github.com/maize-genetics/biokotlin-tools?tab=readme-ov-file#1-maf-to-gvcf-converter).

* Find maximal exact matches between ropebwt3 index and reads:
  ```shell
  phg align-reads \
      --index ropebwt.fmd \
      --query query.fastq \
      --min-smem-len 31 \
      --threads 4 \
      --output example.bed
  ```

* Create a PS4G file from ropebwt3 BED data:
  ```shell
  phg convert-bed-to-ps4g \
      --db-path /my/db/uri \
      --data-set hvcf \
      --sample-names /my/sample_names.txt \
      --output-dir /my/ps4g_output_dir
  ```

* Impute parental genotypes from a PS4G file using the Viterbi algorithm:
  ```shell
  phg impute-path-from-ps4g \
      --read-file /path/to/ps4g_file.ps4g \
      --output-dir /my/output_dir
  ```

* Calculate state probabilities from a PS4G file using the forward-backward algorithm:
  ```shell
  phg impute-bin-probabilities \
      --read-file /path/to/ps4g_file.ps4g \
      --output-dir /my/output_dir
  ```
  
## Detailed walkthrough

### Run ropebwt3 indexing by full length chromosomes

> Creates a ropeBWT3 index for a set of assemblies using the full
> length indexing method. Each FASTA is taken one at a time and is
> processed and indexed into the ropeBWT3 index. Once the initial
> index is finished, the `.fmr` index is converted to `.fmd` and the
> suffix array is built.

**Command** - `rope-bwt-chr-index`

**Example**

```shell
phg rope-bwt-chr-index \
    --keyfile keyfile.txt \
    --output-dir /path/to/output/bed/files/ \
    --index-file-prefix phgIndex \
    --threads 20 
```

**Parameters**

| Parameter name        | Description                                                                                                                                               | Default value | Required?        |
|-----------------------|-----------------------------------------------------------------------------------------------------------------------------------------------------------|---------------|------------------|
| `--keyfile`           | Tab-delimited file containing 2 columns: `Fasta` and `SampleName`. `Fasta` is the full path to the FASTA file, and `SampleName` is the name for assembly. | _None_        | :material-check: |
| `--output-dir`        | Output directory where the index files will be written.                                                                                                   | _None_        | :material-check: |
| `--index-file-prefix` | Prefix for the ropebwt3 index file. This prefix will be added to the output directory and used for generated index files.                                 | _None_        | :material-check: |
| `--threads`           | Number of threads to use for index creation.                                                                                                              | `3`           |                  |
| `--delete-fmr-index`  | Delete the `.fmr` index file after converting to `.fmd`.                                                                                                  | `true`        |                  |
| `--conda-env-prefix`  | Prefix for the Conda environment to use. If provided, this should be the full path to the Conda environment.                                              | `""`          |                  |
| `--sample-name-first` | Rename contigs as `sampleName_contigName` instead of the default `contigName_sampleName`. Use `--no-sample-name-first` to disable.                        | `false`       |                  |

!!! note
    * `--keyfile` is a tab-delimited file with 2 columns with names
    `Fasta` and `SampleName`. `Fasta` needs the **full path** for each
    assembly FASTA file and `SampleName` needs to be the name you want
    included in the contig name. The first step of the indexer is to
    open up each FASTA file and rename the contigs to include the
    provided sample name separated by an '_' (e.g., `chr1_lineA` by
    default, or `lineA_chr1` if `--sample-name-first` is set).
    * `--index-file-prefix` is the prefix for all the output index files.
    This tool will make a number of files (some temporary) while it is
    running each with this prefix. **There should not be an extension
    here as this will be added as need be**.


!!! note
    Be sure to include your reference fasta file in the `--keyfile` as well.

!!! note
    The SampleName should not have any underscores in it. We rename the 
    contigs in the assembly fasta file temporarily so that RopeBWT3 can 
    differentiate between contigs of the same name but coming from 
    different assemblies (e.g., `chr1`, `chr2`, ... etc.).

!!! warning "Keep `--sample-name-first` consistent"
    The contig naming order chosen here (`--sample-name-first` on or off)
    is baked into the RopeBWT3 index and must exactly match the value
    passed to `build-spline-knots` and `convert-ropebwt2ps4g-file` below.
    If any of the three commands disagrees with the others, the spline
    and gamete lookups will silently fail to match aligned contigs and
    produce no hits.

<br>
<hr/>


### Build spline knots

> Build spline knot points from gVCF or hVCF data

**Command** - `build-spline-knots`

**Example**

```bash
build-spline-knots \
  --vcf-dir /data/hvcf_files \
  --output-dir /results/spline_knots \
  --vcf-type hvcf \
  --num-bps-per-knot 75000 \
  --random-seed 42
```

**Parameters**

| Parameter name       | Description                                                                                                                                                                               | Default value | Required?        |
|----------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|---------------|------------------|
| `--vcf-dir`          | Directory containing the hVCF or gVCF files.                                                                                                                                              | `""`          | :material-check: |
| `--vcf-type`         | Type of VCFs to build the splines from. Accepts `"hvcf"` or `"gvcf"`.                                                                                                                     | `"hvcf"`      |                  |
| `--output-dir`       | Output directory to write the spline knots to.                                                                                                     | `""`          | :material-check: |
| `--min-indel-length` | Minimum length of an indel to break up the running block for spline creation of gVCFs. Ignored if `--vcf-type` is `hvcf`.                                                                 | `10`          |                  |
| `--num-bps-per-knot` | Maximum number of base pairs per knot for each contig’s spline. The actual number may be lower if a contig has fewer bases.                                                               | `50000`       |                  |
| `--contig-list`      | Comma-separated list of chromosomes to include in spline generation. If not provided, all chromosomes will be included.                                                                    | `""`          |                  |
| `--random-seed`      | Random seed used for downsampling the number of points per chromosome. Ensures reproducibility.                                                                                           | `12345`       |                  |
| `--sample-name-first` | Build spline knot keys as `sampleName_contigName` instead of the default `contigName_sampleName`. This must match the value used for `rope-bwt-chr-index`.                               | `false`       |                  |

<br>
<hr/>

### Align reads to ropebwt3 index

> This command serves as a high-level wrapper around the
> [`ropebwt3 mem`](https://github.com/lh3/ropebwt3?tab=readme-ov-file#finding-maximal-exact-matches) 
> algorithm, providing a streamlined interface for aligning short 
> sequencing reads to a pre-built **FM-index** reference.
> 
> This command identifies **Super-Maximal Exact Matches (SMEMs)** between 
> query reads and the indexed reference, efficiently mapping reads to genomic 
> coordinates. Results are exported in **BED** format for easy visualization 
> and downstream PS4G construction (_see next section_).

**Command** - `align-reads`

**Example**

```shell
phg align-reads \
    --index ropebwt.fmd \
    --query query.fastq \
    --min-smem-len 31 \
    --threads 4 \
    --output example.bed
```

**Parameters**

| Parameter name     | Description                                                                                                                                     | Default value | Required?        |
|--------------------|-------------------------------------------------------------------------------------------------------------------------------------------------|---------------|------------------|
| `--index`          | Path to the [ropebwt3](https://github.com/lh3/ropebwt3) **FM-index** (`.fmd`) file used as the reference for read alignment.                    | `""`          | :material-check: |
| `--query`          | Input FASTQ file containing reads to align. Supports both uncompressed and `.gz`-compressed files.                                              | `""`          | :material-check: |
| `--min-smem-len`   | Minimum **SMEM (Super-Maximal Exact Match)** length used as a seed for alignment. Larger values produce fewer but more specific matches.        | `31`          |                  |
| `--threads`        | Number of threads to use for parallel processing during alignment. Improves performance on multicore systems.                                   | `1`           |                  |
| `--output`         | Output file in **BED** format containing aligned read intervals, mapping quality, and strand information.                                       | `""`          | :material-check: |

<br>
<hr/>

### Create a PS4G file from ropebwt3 BED data

> Convert a [ropebwt3 BED](https://github.com/lh3/ropebwt3?tab=readme-ov-file#finding-maximal-exact-matches)
> file into a [PS4G (positional support for gamete) file](ps4g_specifications.md).

!!! note
    This command will only work with ropebwt3 files where the reads
    are aligned to the whole assembly chromosome using the
    [`mem`](https://github.com/lh3/ropebwt3?tab=readme-ov-file#finding-maximal-exact-matches)
    command. MEMs (**M**aximal **E**xact **M**atche**s**) are used
    to determine what the optimal mappping is. One downside to this
    approach is that if a SNP is in the middle of the read, the
    mappings will be ignored. We may integrate running this in
    conjunction with ropebwt3's [Burrows-Wheeler Aligner's Smith-Waterman Alignment (BWA-SW)](https://doi.org/10.1093/bioinformatics/btp698)
    approach (i.e., the [`sw`](https://github.com/lh3/ropebwt3?tab=readme-ov-file#local-alignment)
    command) in a future update.

**Command** - `convert-ropebwt2-ps4g-file`

**Example**

```shell
phg convert-ropebwt2-ps4g-file \
    --ropebwt-bed /data/alignments/sample.mem.bed \
    --output-dir /results/ps4g \
    --spline-knot-dir /refs/spline_knots \
    --min-mem-length 148 \
    --max-num-hits 50 \
    --sort-positions
```

**Parameters**

| Parameter name        | Description                                                                                                                                                                                                 | Default value | Required?        |
|-----------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|---------------|------------------|
| `--ropebwt-bed`       | Path to the RopeBWT3 **BED** file (MEM hits per read) to convert into PS4G.                                                                                                                                 | `""`          | :material-check: |
| `--output-dir`        | Output directory where the generated **PS4G** file will be written.                                                                                                                                         | `""`          | :material-check: |
| `--spline-knot-dir`   | Directory containing **Spline Knot** lookup files (per contig / sample) used to transform MEM positions into consensus PS4G positions.                                                                      | `""`          | :material-check: |
| `--min-mem-length`    | Minimum length of a match (MEM) to be considered for consensus. Shorter MEMs are ignored.                                                                                                                   | `148`         |                  |
| `--max-num-hits`      | Maximum total number of hits allowed (sum across best MEMs). If a read hits more haplotypes than this, it is ignored.                                                                                       | `50`          |                  |
| `--sort-positions`    | Sort positions in the resulting PS4G file. Use `--no-sort-positions` to disable.                                                                                                                            | `true`        |                  |
| `--sample-name-first` | Reconstruct aligned contig names as `sampleName_contigName` instead of the default `contigName_sampleName` when looking up gametes. This must match the value used for `rope-bwt-chr-index` and `build-spline-knots`. | `false`       |                  |

!!! note
    ropebwt3 can hit more than the value provided in the
    `--max-num-hits` parameter but any alignment hitting more
    haplotypes than this will be ignored.

**Command** - `impute-path-from-ps4g`

**Example**

```shell
phg impute-path-from-ps4g \
    --read-file /data/my_ps4g_file.ps4g \
    --output-dir /results/ps4g \
    --path-type diploid \
    --n-parents 15 \
    --bin-size 512
```

**Parameters**

| Parameter name     | Description                                                                                                        | Default value | Required?        |
|--------------------|--------------------------------------------------------------------------------------------------------------------|---------------|------------------|
| `--path-keyfile`   | Name of tab-delimited key file. Columns for samplename and filename are required.                                  | `""`          | :material-check: |
| `--read-file`      | The name of a ps4g file created by align-reads.                                                                    | `""`          | :material-check: |
| `--output-dir`     | The directory where the imputed haplotypes will be written for each sample. File names will be <sampleName>_imputed_path.bed. | `""`          | :material-check: |
| `--path-type`      | The type of path to find. Must be lower case 'haploid' or 'diploid'. 'haploid' infers a single path through the graph. | `haploid`     |                  |
| `--prob-correct`   | The probability that a read maps to correct haplotype.                                                             | `0.98`        |                  |
| `--prob-switch`    | The probability of a path switch (a recombination) across `--prob-switch-distance` base pairs, scaled to each step's actual distance. | `1e-16`       |                  |
| `--prob-switch-distance` | The distance `--prob-switch` is quoted over, in base pairs.                                                  | `1000000`     |                  |
| `--cross-type`     | For a diploid path, the pedigree of the sample: `inbred` (a cross of two inbred lines, 2 parents) or `heterozygous` (a cross of two heterozygous diploids, 4 parent gametes). Uses the exact transitions of that cross followed by `--selfing-generations` of selfing in place of the independent-haplotype model. Requires `--selfing-generations`. | not set       |                  |
| `--selfing-generations` | Generations of selfing after the F1: 0 is the F1 itself (`heterozygous` only), 1 the S1 (= F2), 5 an S5 (= F6). Requires `--cross-type`. | not set       |                  |
| `--n-parents`      | Restrict the number of parents used for imputation to this number. Default (0) uses all parents. With `--cross-type`, leave it out or set it to that cross type's 2 or 4. | `0`           |                  |
| `--bin-size`       | The bin size used to create the ps4g file.                                                                         | `256`         |                  |
| `--expand-bins`    | Write one output record per bin instead of merging adjacent bins that have identical parents into a single record. | `false`       |                  |
| `--contigs-to-use` | A list of contigs to be imputed. If no list is supplied, all contigs in the ps4g file will be imputed.             | `""`          |                  |
| `--presence-file`  | Anchor presence table built from a ropebwt3 lift file by `build-presence-table`                                    | `""`          |                  |
| `--pav-threshold`  | A founder whose anchor presence in a window is at or below this fraction is treated as absent. Used with `--presence-file`. | `0.02`        |                  |
| `--pav-damping`    | Determines the strength of the pav correction. 1.0 is fully corrected while 0.0 is no correction. Used with `--presence-file`. | `1.0`         |                  |

!!! note
    One of `--path-keyfile` or `--read-file` is required.
    By default a diploid path is found as for an inbreeding coefficient of 0, with the two haplotypes switching independently, and a haploid path as for an inbreeding coefficient of 1.
    `--cross-type inbred` with `--selfing-generations` is for recombinant inbred lines and other selfed progeny of a biparental cross. Under the independent-haplotype model a change from one homozygous parent to the other costs two switches, so it is often drawn as two heterozygous breakpoints with a short heterozygous segment between them. The selfing model uses the exact two-locus transitions for an F1 followed by N generations of selfing: a homozygous breakpoint costs about one crossover, heterozygous segments are short, and the expected heterozygosity is 2^-N. `--prob-switch` still sets the overall smoothing, as the recombination fraction for each step. Getting N off by one makes little difference. The options are refused for haploid paths. On maize NAM RILs (GBS reads, `--n-parents 2 --selfing-generations 5 --prob-switch 1e-16`, now written `--cross-type inbred --selfing-generations 5`), the homozygous breakpoint counts matched the published counts closely, while the independent-haplotype model found only about half of them.
    ```shell
    phg impute-path-from-ps4g \
        --path-keyfile /data/ril_keyfile.txt \
        --output-dir /results/ril_paths \
        --path-type diploid \
        --cross-type inbred \
        --selfing-generations 5
    ```
    `--cross-type heterozygous` is for progeny of a cross between two heterozygous diploids, P1 = (1a, 1b) and P2 = (2a, 2b), such as clonal crops, and their selfed descendants. The 4 most likely parent gametes are chosen, and the path uses the exact transitions of that pedigree: in an F1 (`--selfing-generations 0`) one haplotype always comes from each parent, and each switches only between its own parent's two gametes. Which two of the four gametes came from the same parent is found from the reads: the path is found under each of the three possible pairings, and the one with the most likely path is kept. When unsure of the generation, round `--selfing-generations` up; too low a value does far more harm than too high.
    Earlier versions took `--selfing-generations` with `--n-parents` and no `--cross-type`. That form is now refused: add `--cross-type inbred`, which gives the same paths with 2 parents.
    `--prob-switch` is charged for the base pairs between consecutive bins with reads (the difference in bin index times `--bin-size`), so its meaning does not change with `--bin-size` or with read coverage. Over a distance `d` the probability of staying on the same parent is `exp(-r d)`, where `r = -ln(1 - prob-switch) / prob-switch-distance`.
    `--expand-bins` is a flag. If entered without a parameter, its value is set to true.
    `--bin-size` must match the ps4g file, so that the output positions are correct.
    `--contigs-to-use` takes either a comma-separated list of contig names or the name of a file containing the contig names, one per line.
    The defaults for `--pav-threshold` and `--pav-damping` were determined to be optimal for simulated maize F1 and F2 reads and improved both parent calling and SNP accuracy.

**Command** - `build-presence-table`

**Example**

```shell
phg build-presence-table \
    --lift-file /data/my_lift_file.lift \
    --length-file /data/my_length_file.fmd.len.gz \
    --reference-prefix "B73" \
    --window-size 50000 \
    --output-file /data/presence.tbl 
```

**Parameters**

| Parameter name       | Description                                                                                                  | Default value | Required?        |
|----------------------|--------------------------------------------------------------------------------------------------------------|---------------|------------------|
| `--lift-file`        | The binary map written by `ropebwt3 lift`.                                                                   |               | :material-check: |
| `--length-file`      | The index's gzipped sequence-length file (.fmd.len.gz).                                                      |               | :material-check: |
| `--reference-prefix` | The taxon name of the reference, used to find its chromosomes in the length file as <reference-prefix>_chr*. |               | :material-check: |
| `--window-size`      | Window size in base pairs.                                                                                   | `50000`       |                  |
| `--output-file`      | The presence table to write.                                                                                 |               | :material-check: |

!!! note This table is required for PAV correction for diploid paths by impute-path-from-ps4g.


**Command** - `impute-bin-probabilities`

**Example**

```shell
phg impute-bin-probabilities \
    --read-file /data/my_ps4g_file.ps4g \
    --output-dir /results/ps4g \
    --impute-type diploid \
    --n-parents 10 \
    --bin-size 256
```

**Parameters**

| Parameter name     | Description                                                                                                                   | Default value | Required?        |
|--------------------|-------------------------------------------------------------------------------------------------------------------------------|---------------|------------------|
| `--path-keyfile`   | Name of tab-delimited key file. Columns for samplename and filename are required.                                             | `""`          | :material-check: |
| `--read-file`      | The name of a ps4g file created by align-reads.                                                                               | `""`          | :material-check: |
| `--output-dir`     | The directory where the probabilities will be written for each sample. File names will be <sampleName>_imputed_probabilities.txt. | `""`          | :material-check: |
| `--impute-type`    | The type of genotype probabilities to calculate. Must be lower case 'haploid' or 'diploid' (without quotes).                  | `haploid`     |                  |
| `--prob-correct`   | The probability that a read maps to correct haplotype.                                                                        | `0.98`        |                  |
| `--prob-switch`    | The probability of a path switch (a recombination) across `--prob-switch-distance` base pairs, scaled to each step's actual distance. | `1e-16`       |                  |
| `--prob-switch-distance` | The distance `--prob-switch` is quoted over, in base pairs.                                                             | `1000000`     |                  |
| `--cross-type`     | For diploid imputation, the pedigree of the sample, `inbred` or `heterozygous`, as in `impute-path-from-ps4g`. Requires `--selfing-generations`. | not set |                  |
| `--selfing-generations` | Generations of selfing after the F1, as in `impute-path-from-ps4g`. Requires `--cross-type`. | not set |                  |
| `--n-parents`      | Restrict the number of parents used for imputation to this number. Default (0) uses all parents. With `--cross-type`, leave it out or set it to that cross type's 2 or 4. | `0`           |                  |
| `--presence-file`  | Anchor presence table built from a ropebwt3 lift file by `build-presence-table`. Diploid only.                                | `""`          |                  |
| `--pav-threshold`  | A founder whose anchor presence in a window is at or below this fraction is treated as absent. Used with `--presence-file`.   | `0.02`        |                  |
| `--pav-damping`    | Determines the strength of the pav correction. 1.0 is fully corrected while 0.0 is no correction. Used with `--presence-file`. | `1.0`         |                  |
| `--min-prob-ratio` | At each position, only states with probability greater than this fraction of the largest are reported.                        | `0.05`        |                  |
| `--bin-size`       | The bin size used to create the ps4g file.                                                                                    | `256`         |                  |
| `--contigs-to-use` | A list of contigs to be imputed. If no list is supplied, all contigs in the ps4g file will be imputed.                        | `""`          |                  |

!!! note
The model is the one `impute-path-from-ps4g` uses: the same gameteset emission, the same distance-scaled `--prob-switch`, the same presence/absence correction when `--presence-file` is given, and a uniform initial state distribution. A diploid state's two haplotypes switch independently unless `--cross-type` is given, in which case that cross's transitions and initial genotype frequencies are used, as `impute-path-from-ps4g` uses them with the same options. For a heterozygous cross, the pairing of the four parent gametes with the highest likelihood is used. So the state with the highest posterior at a bin normally matches the `impute-path-from-ps4g` path there, and the posteriors show how certain each call is. For a recombinant inbred line, `--cross-type inbred --selfing-generations 5` gives, at each bin, the probability that the line is homozygous for either parent or heterozygous, which shows how confident each heterozygous segment and each breakpoint is.
The output has one row per reported state per bin with reads: contig, bin start (bin index times `--bin-size`), state, and posterior probability. A diploid state is an ordered pair, written `(parent1,parent2)`.
`--bin-size` must match the ps4g file, so that the output positions are correct.
`--contigs-to-use` takes either a comma-separated list of contig names or the name of a file containing the contig names, one per line.