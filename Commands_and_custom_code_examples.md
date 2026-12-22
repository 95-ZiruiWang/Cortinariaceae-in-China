# Commands and custom code examples

Supplementary material for “Phylogenomics of *Cortinariaceae*, with studies on species from China”.

Names in angle brackets, such as `<sample_list>` and `<tree_file>`, stand for values or files supplied by the user. Several examples call scripts that are not included here.

<a name="section-1"></a>

## 1. Quality-control commands for fastp

```bash
for sample in <sample_list>; do
  fastp \
    -i <raw_reads_dir>/${sample}/${sample}_R1.fq.gz \
    -I <raw_reads_dir>/${sample}/${sample}_R2.fq.gz \
    -o <clean_reads_dir>/${sample}/${sample}_R1.clean.fq.gz \
    -O <clean_reads_dir>/${sample}/${sample}_R2.clean.fq.gz \
    -h <fastp_report_dir>/${sample}.html \
    --verbose --disable_adapter_trimming --dont_eval_duplication --disable_trim_poly_g \
    --cut_front --cut_tail --cut_right --cut_mean_quality 30 \
    --trim_front1 6 --trim_front2 6 --trim_tail1 90 --trim_tail2 90
done
```

<a name="section-2"></a>

## 2. Assembly commands for SPAdes

```bash
for sample in <sample_list>; do
  spades.py \
    -1 <clean_reads_dir>/${sample}/${sample}_R1.clean.fq.gz \
    -2 <clean_reads_dir>/${sample}/${sample}_R2.clean.fq.gz \
    -o <spades_output_dir>/${sample} \
    -k 21,33,55,77 \
    --tmp-dir <spades_tmp_dir>/${sample}
done
```

<a name="section-3"></a>

## 3. Quality-assessment commands for BUSCO

```bash
busco \
  -i <assembly_dir>/<sample_id>/scaffolds.fasta \
  -o <busco_output_dir>/<sample_id> \
  -m geno \
  -l <busco_database_dir>/agaricales_odb10
```

<a name="section-4"></a>

## 4. Alignment and trimming commands for MAFFT and trimAl

```bash
mafft-linsi --maxiterate 1000 --localpair <input_gene_fasta> > <aligned_gene_fasta>
trimal -in <aligned_gene_fasta> -out <trimmed_gene_fasta> -gappyout -keepseqs
```

<a name="section-5"></a>

## 5. Core workflow of `Busco_to_supermatrix.ipynb`

```python
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

busco_dir = Path("<BUSCO_single_copy_dir>")
samples = sorted([p.name for p in busco_dir.iterdir() if p.is_dir()])
gene_counts = {}

for sample in samples:
    for fasta in (busco_dir / sample).glob("*.fna"):
        gene_counts[fasta.stem] = gene_counts.get(fasta.stem, 0) + 1

threshold = int(len(samples) * 0.95)
core_genes = sorted([g for g, n in gene_counts.items() if n >= threshold])

for gene in core_genes:
    records = []
    for sample in samples:
        f = busco_dir / sample / f"{gene}.fna"
        if f.exists():
            rec = next(SeqIO.parse(f, "fasta"))
            records.append(SeqRecord(rec.seq, id=sample, description=""))
    SeqIO.write(records, f"<core_gene_dir>/{gene}.fasta", "fasta")

seq_coll = {sample: "" for sample in samples}
partitions = []
current = 1
for aln in sorted(Path("<trimmed_alignment_dir>").glob("*.fasta")):
    records = SeqIO.to_dict(SeqIO.parse(aln, "fasta"))
    aln_len = len(next(iter(records.values())).seq)
    start, end = current, current + aln_len - 1
    partitions.append((aln.stem, start, end))
    for sample in samples:
        seq_coll[sample] += str(records[sample].seq) if sample in records else "-" * aln_len
    current = end + 1

SeqIO.write([SeqRecord(Seq(seq), id=s, description="") for s, seq in seq_coll.items()],
            "<concat_matrix_fasta>", "fasta")
```

<a name="section-6"></a>

## 6. Core workflow of `alignment_metrics.py`

```python
VALID = {"A", "C", "G", "T"}

def site_metrics(seqs):
    variable_sites = 0
    parsimony_informative_sites = 0
    for col in zip(*seqs):
        counts = {}
        for base in col:
            if base in VALID:
                counts[base] = counts.get(base, 0) + 1
        if len(counts) >= 2:
            variable_sites += 1
        if sum(v >= 2 for v in counts.values()) >= 2:
            parsimony_informative_sites += 1
    return variable_sites, parsimony_informative_sites

def gap_fraction(seqs):
    total = len(seqs) * len(seqs[0])
    return sum(seq.count("-") for seq in seqs) / total

def rcv(seqs):
    total_counts = {b: 0 for b in VALID}
    per_taxon = []
    for seq in seqs:
        counts = {b: 0 for b in VALID}
        for base in seq:
            if base in VALID:
                counts[base] += 1
                total_counts[base] += 1
        per_taxon.append(counts)
    mean_counts = {b: total_counts[b] / len(seqs) for b in VALID}
    numerator = sum(abs(c[b] - mean_counts[b]) for c in per_taxon for b in VALID)
    return numerator / (len(seqs) * len(seqs[0]))
```

<a name="section-7"></a>

## 7. Tree-inference commands for IQ-TREE, ASTRAL and wASTRAL

```bash
iqtree2 -s <trimmed_gene_alignment> -st DNA -m MFP -bb 1000 -pre <gene_prefix>
nw_ed <gene_treefile> 'i & b<=10' o > <gene_tree_ufboot10_collapsed>

iqtree2 -s <concat_matrix_fasta> -st DNA -p <partition_model_file> \
  -bb 1000 -alrt 1000 -pre <concat_prefix>

astral4 -i <collapsed_gene_tree_collection> -o <astral_tree>
wastral -i <gene_tree_collection> -o <wastral_tree> --bootstrap
```

<a name="section-8"></a>

## 8. Core workflow of `run_delta_support.sh`

```bash
iqtree2 -s <M95_concat_matrix> -spp <M95_partition_model_file> -st DNA \
  --trees <two_candidate_trees> -n 0 --sitelh -pre <sitelh_prefix>

python <summarise_sitelh_by_gene.py> \
  --sitelh <sitelh_file> \
  --partitions <partition_model_file> \
  --out <delta_GLS_table>

astral4 -i <single_gene_tree> -c <candidate_tree_pruned_to_gene_taxa> -o <score_tree>
python <summarise_astral_scores.py> --scores <score_files> --out <delta_GQS_table>
```

<a name="section-9"></a>

## 9. Core workflows of `run_genus_topology_core_median.R` and `run_integrated_tree_space.R`

> The function `collapse_to_genus()` is a placeholder. It returns the input tree unchanged. The comparison of unrooted genus-level trees in Figure 5b is omitted here.

```r
library(ape)

trees <- read.tree("<tree_collection_file>")
map <- read.table("<sample_to_genus_table>", header = TRUE, sep = "\t")

collapse_to_genus <- function(tr) {
  # Prune trees using the sample-to-genus mapping to generate genus-level backbone topologies.
  # The actual scripts also remove branch lengths, node labels and support values to compare topology equivalence.
  tr
}

genus_trees <- lapply(trees, collapse_to_genus)
topology_id <- vapply(genus_trees, function(tr) write.tree(tr), character(1))
topology_table <- table(topology_id)

rf_matrix <- matrix(0, length(genus_trees), length(genus_trees))
for (i in seq_along(genus_trees)) {
  for (j in seq_along(genus_trees)) {
    rf_matrix[i, j] <- dist.topo(genus_trees[[i]], genus_trees[[j]], method = "PH85")
  }
}
```

<a name="section-10"></a>

## 10. Core workflow of `run_topology_tests.sh`

```bash
iqtree2 -s <M95_concat_matrix> -p <M95_partition_model_file> \
  --trees <candidate_tree_set> \
  -n 0 --test 10000 --test-weight --test-au \
  --prefix <topology_test_prefix>
```

<a name="section-11"></a>

## 11. Core workflows of scripts for EQP-IC

```bash
Rscript 28.3_prepare_t1_t2_quartetscore_inputs.R \
  --gene-trees <gene_tree_collection> \
  --reference-trees <T1_T2_reference_trees> \
  --sample-map <sample_to_genus_table> \
  --outdir <quartet_input_dir>

QuartetScores -r <reference_tree> -e <evaluation_trees> -o <quartet_score_tree>

Rscript 28.3_summarize_quartet_scores_T1_T2.R \
  --input <quartet_score_outputs> \
  --out <eqpic_summary_table>
```

<a name="section-12"></a>

## 12. Core workflow of `run_genus_pairwise_distance.py`

```python
VALID = {"A", "C", "G", "T"}

def p_distance(seq1, seq2):
    comparable = 0
    differences = 0
    for a, b in zip(seq1, seq2):
        if a in VALID and b in VALID:
            comparable += 1
            differences += int(a != b)
    return differences / comparable if comparable else None

distances = {}
for sample_a, seq_a in sequences.items():
    for sample_b, seq_b in sequences.items():
        if sample_a < sample_b:
            distances[(sample_a, sample_b)] = p_distance(seq_a, seq_b)
```

<a name="section-13"></a>

## 13. Core commands for Phytop and theta analyses

> The first command illustrates an earlier analysis with wASTRAL. For the Phytop analyses shown in Figures 9 and 11, we obtained the quartet annotations for M95 and G19 with ASTRAL-IV v1.25.4.8 (`-u 2`).

```bash
wastral -i <gene_tree_collection> -o <wastral_tree_with_support> -u 2
phytop <rooted_reference_tree> -pre <phytop_prefix> -tmp <tmp_dir>

astral4 -i <gene_tree_collection> -o <astral_CULength_tree> --length CULength

raxml-ng --evaluate \
  --msa <concat_matrix> \
  --data-type DNA \
  --model GTR+G \
  --tree <astral_CULength_topology> \
  --prefix <raxml_evaluate_prefix> \
  --redo

python 03_compute_targeted_theta_95.py \
  --coalescent-tree <astral_CULength_tree> \
  --mutation-tree <raxml_tree_with_mutation_lengths> \
  --targets <target_node_table> \
  --out <theta_table>
```

<a name="section-14"></a>

## 14. Core workflow for PhyloNet network searches and AIC/AICc/BIC calculations

```bash
pxrr -t <gene_tree_collection> -g <outgroup_id> > <rooted_gene_trees>
python 43_make_phylonet_nexus_custom.py \
  --trees <rooted_gene_trees> \
  --reticulations <H_value> \
  --out <phylonet_nexus>

java -jar PhyloNet.jar <phylonet_nexus> > <phylonet_log>

python 43_calculate_mpl_aic_aicc_bic.py \
  --logs <phylonet_logs> \
  --num-gene-trees <n_gene_trees> \
  --num-taxa <n_taxa> \
  --out <model_selection_table>
```

<a name="section-15"></a>

## 15. Core workflow for QuIBL analyses

```bash
python 44_prepare_quibl.py \
  --gene-trees <rooted_gene_tree_collection> \
  --sample-map <sample_to_group_table> \
  --out <quibl_config>

python QuIBL.py <quibl_config>

python 44_summarize_quibl.py \
  --quibl-output <quibl_raw_csv> \
  --sample-map <sample_to_group_table> \
  --outdir <quibl_summary_dir>
```

<a name="section-16"></a>

## 16. Workflows for HyDe, Pyvolve and VisualHyDe

> The HyDe example omits the `--ignore_amb_sites` option described in Materials and methods. The final command illustrates how to plot the results. The selection of internal nodes for Figure 15 is outside the scope of this example.

```bash
python 45_prepare_hyde_inputs.py \
  --alignment <concat_matrix> \
  --sample-map <sample_to_group_table> \
  --out-prefix <hyde_input_prefix>

run_hyde_mp.py \
  -i <hyde_input_phy> \
  -m <sample_to_group_map> \
  -o <outgroup_label> \
  -n <num_individuals> \
  -t <num_taxa> \
  -s <num_sites> \
  --prefix <hyde_prefix>

individual_hyde_mp.py \
  -i <hyde_input_phy> \
  -m <sample_to_group_map> \
  -o <outgroup_label> \
  --triples <candidate_triples> \
  --prefix <hyde_individual_prefix>

python 45_simulate_null_pyvolve.py \
  --tree <reference_tree> \
  --sites <num_sites> \
  --out <null_alignment>

Rscript 45_plot_hyde_visualhyde_style.R \
  --hyde-results <hyde_filtered_results> \
  --tree <reference_tree> \
  --out <visualhyde_style_plot>
```

<a name="section-17"></a>

## 17. Example visualization script

```r
library(ape)
library(ggplot2)

tree <- read.tree("<tree_file>")
stats <- read.table("<summary_table>", header = TRUE, sep = "\t")

p <- ggplot(stats, aes(x = group, y = value, fill = method)) +
  geom_col(position = "dodge") +
  theme_bw()

ggsave("<output_figure>", p, width = 8, height = 5)
```
