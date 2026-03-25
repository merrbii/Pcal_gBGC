


---

## PAML Species Tree File

Create `species.tree` based on ant phylogenomics and OrthoFinder species tree:

```
6 1
(Nvit, (Obir, ((Cobs, (Mpha, Sinv)), Pcal)));
```

Where:
- **Nvit** = outgroup (parasitoid wasp)
- **Obir** = Dorylinae (early-diverging ant)
- **Pcal** = Pogonomyrmex (Myrmicinae)
- **Cobs** = Cardiocondyla (Myrmicinae)
- **Sinv + Mpha** = Solenopsis + Monomorium (Solenopsidini)

---

### Step 1: Rename sequences (already discussed)

This pipeline start with sequences produced for the molecular evolutionary rates analysis described [here](https://github.com/merrbii/CobsLinkagemapping/blob/main/bioinformatic_pipeline.md#molecular-evolutionary-rates). However, since the sequence names are gene-specific, not species-specific, they need to be renamed first. PAML needs tip labels to match the tree.

```bash
mkdir -p pal2nal_renamed

for f in pal2nal/*.pal2nal.fasta; do
    gene=$(basename $f)
    sed 's/>.*_/>/g' $f > pal2nal_renamed/${gene}
done

# Verify
grep ">" pal2nal_renamed/OG0004717.pal2nal.fasta
```

### Step 2: Convert to PHYLIP

```python
#!/usr/bin/env python3
# convert_to_phylip.py

from Bio import SeqIO
import sys

infile = sys.argv[1]
outfile = sys.argv[2]

records = list(SeqIO.parse(infile, "fasta"))

if len(records) == 0:
    print(f"WARNING: {infile} is empty, skipping", file=sys.stderr)
    sys.exit(0)

n = len(records)
L = len(records[0].seq)

with open(outfile, 'w') as f:
    f.write(f"  {n}  {L}\n")
    for rec in records:
        name = rec.id[:30].ljust(30)
        f.write(f"{name}{str(rec.seq)}\n")
```

```bash
mkdir -p phylip_alignments

ls pal2nal_renamed/*.pal2nal.fasta | parallel -j 50 '
    gene=$(basename {} .pal2nal.fasta)
    python convert_to_phylip.py {} phylip_alignments/${gene}.phy
'

# Verify
ls phylip_alignments/*.phy | wc -l
head -2 phylip_alignments/OG0004717.phy
```

### Step 3: PAML Control File

Create `codeml_ancestral.ctl`:

```
      seqfile = SEQFILE
     treefile = species.tree
      outfile = OUTFILE

        noisy = 0
      verbose = 1
      runmode = 0

      seqtype = 1
    CodonFreq = 2
        clock = 0
        model = 0
      NSsites = 0
        icode = 0
    fix_kappa = 0
        kappa = 2
    fix_omega = 0
        omega = 0.4

  RateAncestor = 1

        getSE = 0
   Small_Diff = .5e-6
```

### Step 4: Run PAML

```bash
mkdir -p paml_output

ls phylip_alignments/*.phy | xargs -n1 basename | sed 's/.phy//' | \
    parallel -j 50 '
        mkdir -p paml_output/{1}
        sed -e "s|SEQFILE|../../phylip_alignments/{1}.phy|" \
            -e "s|OUTFILE|{1}_codeml.out|" \
            codeml_ancestral.ctl > paml_output/{1}/codeml.ctl
        cp species.tree paml_output/{1}/
        cd paml_output/{1}
        codeml codeml.ctl > /dev/null 2>&1
        cd ../..
    '
```

### Step 5: Parse and Polarize

Adjust for your needs under **MAIN**. In my case the exact labels were:

Tip: Pcal
Ancestor: node #9

```python
#!/usr/bin/env python3
# parse_and_polarize.py

import os
import sys
from collections import defaultdict

FOURFOLD_PREFIXES = {'GC', 'CG', 'GG', 'CT', 'CC', 'TC', 'AC', 'GT'}
WEAK = set('AT')
STRONG = set('GC')


def parse_rst(rst_file):
    """Extract sequences from PAML rst file"""
    sequences = {}
    reading = False
    found_first = False

    with open(rst_file) as f:
        for line in f:
            if "List of extant and reconstructed sequences" in line:
                if found_first:
                    break  # only parse the first block
                found_first = True
                reading = True
                # Skip the blank line and header line (e.g., "11  2316")
                next(f)
                next(f)
                continue
            if reading:
                line = line.rstrip()
                if not line:
                    continue
                if line.startswith("Overall"):
                    break

                # Format: "name          SEQUENCE"
                # Node format: "node #9       SEQUENCE"
                # Handle "node #N" as a special case
                if line.startswith("node"):
                    # e.g., "node #9           ATG ACT..."
                    match = line.split()
                    # match[0] = "node", match[1] = "#9", rest = codons
                    name = match[0] + " " + match[1]  # "node #9"
                    seq = ''.join(match[2:]).replace(' ', '')
                else:
                    match = line.split()
                    name = match[0]
                    seq = ''.join(match[1:]).replace(' ', '')

                sequences[name] = seq

    return sequences


def analyze_gene(anc_seq, der_seq):
    """Polarize substitutions at 4-fold degenerate sites"""
    results = {
        'W_to_S': 0, 'S_to_W': 0,
        'W_to_W': 0, 'S_to_S': 0,
        'n_fourfold': 0,
        'gc3_anc_strong': 0,
        'gc3_der_strong': 0,
        'gc3_total': 0,
    }

    assert len(anc_seq) == len(der_seq), \
        f"Length mismatch: {len(anc_seq)} vs {len(der_seq)}"
    assert len(anc_seq) % 3 == 0, \
        f"Length {len(anc_seq)} not divisible by 3"

    n_codons = len(anc_seq) // 3

    for i in range(n_codons):
        anc_codon = anc_seq[i*3:(i+1)*3].upper()
        der_codon = der_seq[i*3:(i+1)*3].upper()

        if any(b not in 'ACGT' for b in anc_codon + der_codon):
            continue
        if anc_codon in ('TAA', 'TAG', 'TGA'):
            continue
        if der_codon in ('TAA', 'TAG', 'TGA'):
            continue

        prefix = anc_codon[:2]
        if prefix not in FOURFOLD_PREFIXES:
            continue

        results['n_fourfold'] += 1
        results['gc3_total'] += 1

        if anc_codon[2] in STRONG:
            results['gc3_anc_strong'] += 1
        if der_codon[2] in STRONG:
            results['gc3_der_strong'] += 1

        anc_b = anc_codon[2]
        der_b = der_codon[2]

        if anc_b == der_b:
            continue

        anc_w = anc_b in WEAK
        der_w = der_b in WEAK

        if anc_w and not der_w:
            results['W_to_S'] += 1
        elif not anc_w and der_w:
            results['S_to_W'] += 1
        elif anc_w and der_w:
            results['W_to_W'] += 1
        else:
            results['S_to_S'] += 1

    return results


# ---- MAIN ----
TIP = "Pcal"
ANCESTOR = "node #9"
PAML_DIR = sys.argv[1]

# Header
print('\t'.join([
    'gene_id', 'W_to_S', 'S_to_W', 'W_to_W', 'S_to_S',
    'n_fourfold', 'b_stat', 'GC_star', 'GC3_obs'
]))

for gene_dir in sorted(os.listdir(PAML_DIR)):
    rst_file = os.path.join(PAML_DIR, gene_dir, "rst")
    if not os.path.exists(rst_file):
        continue

    try:
        seqs = parse_rst(rst_file)

        if TIP not in seqs:
            print(f"# SKIP {gene_dir}: {TIP} not found. "
                  f"Available: {list(seqs.keys())}",
                  file=sys.stderr)
            continue
        if ANCESTOR not in seqs:
            print(f"# SKIP {gene_dir}: {ANCESTOR} not found. "
                  f"Available: {list(seqs.keys())}",
                  file=sys.stderr)
            continue

        der_seq = seqs[TIP]
        anc_seq = seqs[ANCESTOR]

        r = analyze_gene(anc_seq, der_seq)

        ws = r['W_to_S']
        sw = r['S_to_W']

        b = ws / (ws + sw) if (ws + sw) > 0 else 'NA'

        n_weak_anc = r['gc3_total'] - r['gc3_anc_strong']
        n_strong_anc = r['gc3_anc_strong']

        if n_weak_anc > 0 and n_strong_anc > 0 and (ws + sw) > 0:
            u = ws / n_weak_anc
            v = sw / n_strong_anc
            gc_star = u / (u + v) if (u + v) > 0 else 'NA'
        else:
            gc_star = 'NA'

        gc3 = r['gc3_der_strong'] / r['gc3_total'] \
            if r['gc3_total'] > 0 else 'NA'

        print('\t'.join(str(x) for x in [
            gene_dir, ws, sw, r['W_to_W'], r['S_to_S'],
            r['n_fourfold'],
            f"{b:.4f}" if isinstance(b, float) else b,
            f"{gc_star:.4f}" if isinstance(gc_star, float) else gc_star,
            f"{gc3:.4f}" if isinstance(gc3, float) else gc3,
        ]))

    except Exception as e:
        print(f"# ERROR {gene_dir}: {e}", file=sys.stderr)
```

```bash
python3 parse_and_polarize.py paml_output > polarization_results.tsv 2> polarization_errors.log

# Quick checks
head polarization_results.tsv
wc -l polarization_results.tsv
cat polarization_errors.log | head -20
```

---

You need a mapping between OG IDs and PCAL gene IDs. The connection is in the original alignment files.

**Extract the mapping:**

```bash
# From the original pal2nal files, grep Pcal headers
for f in pal2nal/*.pal2nal.fasta; do
    og=$(basename $f .pal2nal.fasta)
    gene=$(grep ">" $f | grep "Pcal" | sed 's/>//; s/-T[0-9]*_Pcal//')
    if [ ! -z "$gene" ]; then
        echo -e "${og}\t${gene}"
    fi
done > og_to_pcal_mapping.tsv
```

---

## R Analysis

```r

library(tidyverse)
library(patchwork)

# Load all three files
pol     <- read_tsv("polarization_results.tsv")
mapping <- read_tsv("og_to_pcal_mapping.tsv", col_names = c("gene_id", "Gene"))

# load rr
rr <- read_delim("finalRecombinationRateEstimates.250Kbwind.txt", col_names = T)
rr <- rr[,c(1,11)]
colnames(rr) <- c("window_name", "rr")

# load gene window names:
genewid <- read_delim("genesPcal3.1.matching250windows.tmp.txt", col_names = F)
colnames(genewid) <- c("Gene", "chr", "start", "end", "window_name")

merged2 <- merge(genewid, rr, by = "window_name")

rr      <- merged2 

# Merge
df <- pol %>%
  inner_join(mapping, by = "gene_id") %>%
  inner_join(rr, by = "Gene") %>%
  filter(b_stat != "NA") %>%
  mutate(b_stat  = as.numeric(b_stat),
         GC_star = as.numeric(GC_star),
         GC3_obs = as.numeric(GC3_obs))

cat("Genes merged:", nrow(df), "\n")

# ============================================
# FIRST LOOK: distributions
# ============================================

cat("Mean b:", mean(df$b_stat, na.rm = TRUE), "\n")
cat("Median b:", median(df$b_stat, na.rm = TRUE), "\n")
cat("Total W->S:", sum(df$W_to_S), "\n")
cat("Total S->W:", sum(df$S_to_W), "\n")
cat("Global b:", sum(df$W_to_S) / (sum(df$W_to_S) + sum(df$S_to_W)), "\n")

# ============================================
# TEST 1: Global — is b different from 0.5?
# ============================================

binom.test(sum(df$W_to_S), sum(df$W_to_S) + sum(df$S_to_W), p = 0.5)

# ============================================
# TEST 2: b vs recombination rate (raw)
# ============================================

df_filt <- df %>% filter((W_to_S + S_to_W) >= 5)
cat("Genes with >= 5 informative subs:", nrow(df_filt), "\n")

cor.test(df_filt$b_stat, df_filt$rr, method = "spearman")

# ============================================
# TEST 3: Binned analysis
# ============================================

df_binned <- df %>%
  filter(!is.na(rr)) %>%
  mutate(bin.rr = cut(rr, breaks = c(-1, 0, 1, 5, 10, 15, 20, 200))) %>%
  mutate(bin.rr = factor(as.character(bin.rr), 
                         levels = c("(-1,0]", "(0,1]", "(1,5]", 
                                    "(5,10]", "(10,15]", "(15,20]", 
                                    "(20,200]"))) %>%
  group_by(bin.rr) %>%
  summarise(
    mean_rr  = mean(rr),
    total_WS = sum(W_to_S),
    total_SW = sum(S_to_W),
    b_pooled = total_WS / (total_WS + total_SW),
    n_genes  = n(),
    .groups  = "drop"
  )

print(df_binned, n = 10)

# ============================================
# TEST 4: GC* vs recombination rate (raw)
# ============================================

df_gc <- df_filt %>% filter(!is.na(GC_star))
cor.test(df_gc$GC_star, df_gc$rr, method = "spearman")

# ============================================
# Make figure 3
# ============================================

library(ggbeeswarm)
library(ggpubr)
library(grid)

# Prepare binned data with raw points
df.bin.bgc <- df %>%
  filter(!is.na(rr)) %>%
  mutate(bin.rr = cut(rr, breaks = c(-1, 0, 1, 5, 10, 15, 20, 200))) %>%
  mutate(bin.rr = factor(as.character(bin.rr),
                         levels = c("(-1,0]", "(0,1]", "(1,5]",
                                    "(5,10]", "(10,15]", "(15,20]",
                                    "(20,200]")))

# ---- Panel A: b statistic ----

p5.bin <- ggplot(df.bin.bgc %>% filter((W_to_S + S_to_W) >= 5), 
                 aes(x = bin.rr, y = b_stat)) +
  geom_quasirandom(alpha = .2, size = 1, pch = 21, stroke = 0, 
                   fill = "#D6604D", color = "#D6604D", width = 1/6) +
  geom_boxplot(alpha = .2, outlier.colour = NA, width = .5, 
               lwd = .5, color = "black") +
  geom_smooth(method = "glm", se = TRUE, 
              aes(x = as.numeric(bin.rr), y = b_stat), 
              size = .6, alpha = .2, color = "black", fill = "#D6604D") +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey40") +
  ylab(expression(italic(b))) +
  scale_x_discrete(name = "binned recombination rate (cM/Mb)", 
                   labels = c("0", "1", "5", "10", "15", "20", ">20")) +
  theme_classic2() +
  theme(axis.text = element_text(face = "bold", size = 10),
        axis.title.y = element_text(angle = 0, vjust = .5),
        legend.position = "none",
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1)) +
  annotation_custom(grobTree(textGrob(
    expression(paste(italic(rho), " = 0.073; ", italic(p), " = 1.7e-07")), 
    x = 0.2, y = 0.95, hjust = 0,
    gp = gpar(col = "black", fontsize = 10, fontface = "bold")))) + 
  ggtitle("A")

# ---- Panel B: GC* ----

p6.bin <- ggplot(df.bin.bgc %>% filter(!is.na(GC_star), (W_to_S + S_to_W) >= 5), 
                 aes(x = bin.rr, y = GC_star)) +
  geom_quasirandom(alpha = .2, size = 1, pch = 21, stroke = 0, 
                   fill = "#D6604D", color = "#D6604D", width = 1/6) +
  geom_boxplot(alpha = .2, outlier.colour = NA, width = .5, 
               lwd = .5, color = "black") +
  geom_smooth(method = "glm", se = TRUE, 
              aes(x = as.numeric(bin.rr), y = GC_star), 
              size = .6, alpha = .2, color = "black", fill = "#D6604D") +
  ylab("GC*") +
  scale_x_discrete(name = "binned recombination rate (cM/Mb)", 
                   labels = c("0", "1", "5", "10", "15", "20", ">20")) +
  theme_classic2() +
  theme(axis.text = element_text(face = "bold", size = 10),
        axis.title.y = element_text(angle = 0, vjust = .5),
        legend.position = "none",
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1)) +
  annotation_custom(grobTree(textGrob(
    expression(paste(italic(rho), " = 0.21; ", italic(p), " < 2.2e-16")), 
    x = 0.2, y = 0.95, hjust = 0,
    gp = gpar(col = "black", fontsize = 10, fontface = "bold")))) + 
  ggtitle("B")

# ---- Combine ----
egg::ggarrange(p5.bin, p6.bin, nrow = 1)

        
dev.print(pdf, "~/sciebo/Postdoc/collabs/pogo/Pcal3.1/linkageMapping/analyses/gBGC/Figure3_gBGC.pdf", height=3, width=6.5)
```

---
