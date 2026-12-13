# Fetal splice paths and promoter attribution

Use a working copy. Run **python -B reproduce.py** inside this directory with Python 3.11+, NumPy, pandas, Matplotlib, isal and pyahocorasick. The figure uses Arial. The script starts at candidate alignments, read hits and the junction extract. It regenerates the new fetal tests and prenatal.pdf, including the tables below. It does not rebuild earlier figures. Compressed file timestamps and vector metadata can vary.

## Long reads

The accession manifest is long_sources.tsv. The file long_audit.tsv records FASTQ read counts, bases, MD5 values and sequence overlap. The ordered digest is SHA-256 over consecutive 16-byte BLAKE2b sequence digests. The multiset digest sorts those digests first. The E14.5 runs agree on both. SRR24230457 and derived cell subsets are excluded from inference. Only SRR29089093 and SRR29089092 enter the fetal estimates. The E14.5 strain descriptors differ between archive metadata and the later report. No inference depends on strain. The GRCm38 alignments in fetal.sam.gz include candidates from all six accessions. Local paths in the program header have been shortened.

1. long_evidence.py reads panel.tsv, cell_roles.tsv, signatures.tsv, long_audit.tsv and fetal.sam.gz. The 73 postnatal pairs are fixed. Introns are one-based inclusive. Candidate recognition uses 10 bases per flank on both strands plus extra 17-base windows at Evl. A read enters the panel only if it maps to the nominated junction with exact flanks, mapping quality at least 30, no supplementary alignment and one arm per pair. See mapped_panel.tsv.gz and prenatal_pairs.tsv. The denominator for each arm is the number of qualifying reads. Weight genes equally.
2. mapped_evl.tsv retains the less restrictive screen. For the article and figure, filter evl_prenatal.tsv to target_anchor >= 10. C requires continuity at the acceptor without a preceding intron. U requires the immediately preceding canonical A-to-B-segment splice. Other reads stay separate. The optional tag field is a sequence pattern in the adapter region. It is not a validated molecule identifier. Endpoint collapse is a sensitivity check.
3. sequence_check.py scans the two candidate FASTAs independently of the alignment for an exact B sequence, then joins on read ID. Unassigned rows in unaligned_check.tsv lack an eligible alignment. The 106-base and 86-base tests include all bases from the relevant AUG through the B donor. The codon counts exclude the stop codon. M39 models, their lifted exon blocks, and upstream AUGs appear in evl_m39.gtf, start_models.tsv and upstream_starts.tsv. The optional caps_by_position.tsv records cerebellar tags at or before two additional upstream AUGs. These tags cannot phase initiation to a junction.
4. depth.py checks agreement between the exact B reads and the qualifying alignments. It writes depth_check.tsv and endpoint_check.tsv. The two ages are separate libraries and have overlapping genes.

## Fragment and matrix controls

The hits directory contains exact matches and verification records from 24 source files in sources.tsv. paired.py checks these records, recovers the fragments and exports short_counts.tsv and paired_support.tsv. paired_age.py enumerates 20 × 20 age permutations within sex. Each animal contributes one ratio. The extreme column counts both tails including ties. Flanks are varied from 10 to 25 nt. The V and W probes are auxiliary alternatives, outside the primary four markers.

flow.py uses prenatal_matrix.tsv. Its input contains all plus-strand chr12 rows ending at 108605700–108606011 or starting at 108605700–108606050, plus the direct A splice. Zeros refer to the indicated specimen and junction. Forebrain selection is by source metadata. In sensitivity.tsv, break_even is the U-to-B relative recovery that removes the observed rise under the article's allocation. Infinite values mark comparisons without an initial positive rise. A zero U count is subject to sampling error. The thresholds cannot estimate initiation.

## Optional reconstruction from larger sources

Use a separate copy. Supply the UCSC-style GRCm38 FASTA genome.fa and its .fai, and the M21 transcript file gencode.vM21.transcripts.fa.gz in REF. CHAINS should contain mm39ToMm10.over.chain.gz and mm10ToMm39.over.chain.gz. context.py also requires pyliftover. The exon table and pair roles are included. Run these commands with the corresponding paths.

    python signals.py REF/genome.fa
    python panel.py REF/genome.fa
    python specificity.py REF
    python context.py REF/genome.fa CHAINS
    python scan.py SHORT_FASTQ_DIRECTORY 4
    python long_scan.py LONG_FASTQ_DIRECTORY
    python map_panel.py MINIMAP2_PATH REF/genome.fa

Use all six long-read FASTQs with their original basenames. FASTQ checks include record counts and source MD5. The alignment used minimap2 2.31-r1302 (WGSE 0.4.1), splice:hq, -ub, --eqx and six threads, without an annotation guide. The reference length was 2,730,871,774 bases.

For the optional recount3 reconstruction, place each project's mouse junction row ranges, ID and count matrix in raw/SRP110806 and raw/ERP108893 as RR.gz, ID.gz and MM.gz. Match the compressed hashes in matrix_sources.tsv. Run python edge_tables.py then python check_matrix.py raw/SRP110806 raw/ERP108893. The second program reads the raw Matrix Market text by exact row key and checks every extracted count. Run python -B reproduce.py after reconstruction.
