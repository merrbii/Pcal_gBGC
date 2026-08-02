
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
    """Polarize substitutions at fourfold-degenerate third-codon sites."""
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

        # Restrict to unchanged fourfold-degenerate codon family.
        if anc_codon[:2] != der_codon[:2]:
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
    'n_fourfold', 'b_stat', 'GC3_star', 'GC3_obs'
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
gene_file <- file.path("Data/Pcal_gene_CDS_master.tsv")
gene <- readr::read_tsv(gene_file, show_col_types = FALSE)

################################################################################
# Shared plotting helpers
################################################################################
summarise_by_rr_bin <- function(df, yvar) {
  df %>%
    dplyr::group_by(bin_rr, bin_rr_num) %>%
    dplyr::summarise(
      n = dplyr::n(),
      mean_y = mean(.data[[yvar]], na.rm = TRUE),
      sd_y = sd(.data[[yvar]], na.rm = TRUE),
      se_y = sd_y / sqrt(n),
      .groups = "drop"
    )
}


make_raw_bin_plot <- function(df, yvar, ylab_expr, cor_obj, fill_col, panel_label,
                              xlab = "binned CDS recombination rate (cM/Mb)",
                              add_zero_line = FALSE) {
  
  p <- ggplot(df, aes(x = bin_rr, y = .data[[yvar]])) +
    geom_quasirandom(
      alpha = 0.2,
      size = 1,
      pch = 21,
      stroke = 0,
      fill = fill_col,
      color = fill_col,
      width = 1/6
    ) +
    geom_boxplot(
      alpha = 0.2,
      outlier.colour = NA,
      width = 0.5,
      lwd = 0.5,
      color = "black"
    ) +
    geom_smooth(
      method = "glm",
      se = TRUE,
      aes(x = as.numeric(bin_rr), y = .data[[yvar]], group = 1),
      linewidth = 0.6,
      alpha = 0.2,
      color = "black",
      fill = fill_col
    ) +
    scale_x_discrete(
      name = xlab,
      labels = rr_bin_labels
    ) +
    ylab(ylab_expr) +
    theme_classic2() +
    theme(
      axis.text = element_text(face = "bold", size = 10),
      legend.position = "none",
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 1)
    ) +
    annotate(
      "text",
      x = -Inf,
      y = Inf,
      hjust = -0.05,
      vjust = 1.5,
      fontface = "bold",
      size = 3.2,
      label = make_label(cor_obj)
    ) +
    ggtitle(panel_label)
  
  if (add_zero_line) {
    p <- p + geom_hline(yintercept = 0, linetype = "dashed", color = "grey40")
  }
  
  p
}

make_mean_bin_plot <- function(summary_df, raw_df, yvar, ylab_expr, cor_obj,
                               line_col, fill_col, panel_label,
                               xlab = "binned CDS recombination rate (cM/Mb)",
                               add_zero_line = FALSE,
                               add_line = TRUE) {
  
  p <- ggplot() +
    geom_smooth(
      data = raw_df,
      method = "glm",
      se = TRUE,
      aes(x = as.numeric(bin_rr), y = .data[[yvar]], group = 1),
      linewidth = 0.6,
      alpha = 0.2,
      color = "black",
      fill = fill_col
    ) +
    geom_errorbar(
      data = summary_df,
      aes(x = bin_rr_num, ymin = mean_y - se_y, ymax = mean_y + se_y),
      width = 0.12,
      linewidth = 0.5,
      color = "black"
    )
  
  if (add_line) {
    p <- p +
      geom_line(
        data = summary_df,
        aes(x = bin_rr_num, y = mean_y),
        linewidth = 0.8,
        color = line_col
      )
  }
  
  p <- p +
    geom_point(
      data = summary_df,
      aes(x = bin_rr_num, y = mean_y),
      size = 2,
      pch = 21,
      stroke = 0.4,
      color = line_col,
      fill = line_col
    ) +
    scale_x_continuous(
      name = xlab,
      breaks = seq_along(rr_bin_labels),
      labels = rr_bin_labels
    ) +
    ylab(ylab_expr) +
    theme_classic2() +
    theme(
      axis.text = element_text(face = "bold", size = 10),
      legend.position = "none",
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 1)
    ) +
    annotate(
      "text",
      x = -Inf,
      y = Inf,
      hjust = -0.05,
      vjust = 1.5,
      fontface = "bold",
      size = 3.2,
      label = make_label(cor_obj)
    ) +
    ggtitle(panel_label)
  
  if (add_zero_line) {
    p <- p + geom_hline(yintercept = 0, linetype = "dashed", color = "grey40")
  }
  
  p
}

# Helper: individual gene/CDS-level observations

make_raw_point_plot <- function(
    df,
    yvar,
    ylab_expr,
    cor_obj,
    point_col = "grey40",
    panel_label
) {
  
  label_cor <- paste0(
    "\u03c1 = ",
    signif(cor_obj$rho, 2),
    "; p ",
    format_p_plain(cor_obj$p)
  )
  
  ggplot(
    df,
    aes(
      x = CDS_RR_cM_Mb,
      y = .data[[yvar]]
    )
  ) +
    geom_point(
      alpha = 0.20,
      size = 0.8,
      color = point_col
    ) +
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      se = TRUE,
      color = "black",
      linewidth = 0.8
    ) +
    theme_classic2() +
    labs(
      x = "CDS recombination rate (cM/Mb)",
      y = ylab_expr
    ) +
    theme(
      axis.text = element_text(face = "bold", size = 10),
      axis.title = element_text(size = 10, face = "bold"),
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 1
      )
    ) +
    annotate(
      "text",
      x = -Inf,
      y = Inf,
      hjust = -0.05,
      vjust = 1.5,
      fontface = "bold",
      size = 3.2,
      label = label_cor
    ) +
    ggtitle(panel_label)
}

################################################################################
# Prepare data for plotting
################################################################################

gene_gc <- gene %>%
  dplyr::filter(
    !is.na(CDS_RR_cM_Mb),
    !is.na(GC3_star),
    !is.na(GC3_obs),
    is.finite(CDS_RR_cM_Mb),
    is.finite(GC3_star),
    is.finite(GC3_obs),
    n_fourfold >= 50,
    directional_subs >= 5
  ) %>%
  make_rr_bins("CDS_RR_cM_Mb")

cor_gc3star      <- safe_spearman(gene_gc$CDS_RR_cM_Mb, gene_gc$GC3_star)
cor_gc3obs       <- safe_spearman(gene_gc$CDS_RR_cM_Mb, gene_gc$GC3_obs)
cor_gc3_obs_star <- safe_spearman(gene_gc$GC3_obs, gene_gc$GC3_star)

gc_cor_table <- tibble::tibble(
  comparison = c(
    "CDS_RR_vs_GC3_star",
    "CDS_RR_vs_GC3_obs",
    "GC3_obs_vs_GC3_star"
  ),
  n = c(
    cor_gc3star$n,
    cor_gc3obs$n,
    cor_gc3_obs_star$n
  ),
  rho = c(
    cor_gc3star$rho,
    cor_gc3obs$rho,
    cor_gc3_obs_star$rho
  ),
  p_value = c(
    cor_gc3star$p,
    cor_gc3obs$p,
    cor_gc3_obs_star$p
  )
)

readr::write_tsv(
  gc_cor_table,
  file.path(tab_dir, "Figure3_GC3_correlations_no_b.tsv")
)

wilcox_gc3 <- wilcox.test(gene_gc$GC3_star, gene_gc$GC3_obs, paired = TRUE)

gc3_wilcox_table <- tibble::tibble(
  test = "paired Wilcoxon GC3_star_vs_GC3_obs",
  n = nrow(gene_gc),
  p_value = wilcox_gc3$p.value,
  statistic = unname(wilcox_gc3$statistic),
  median_GC3_star = median(gene_gc$GC3_star, na.rm = TRUE),
  median_GC3_obs = median(gene_gc$GC3_obs, na.rm = TRUE),
  median_delta_GC3 = median(gene_gc$GC3_star - gene_gc$GC3_obs, na.rm = TRUE)
)

readr::write_tsv(
  gc3_wilcox_table,
  file.path(tab_dir, "Figure3_GC3star_vs_GC3obs_wilcoxon.tsv")
)

################################################################################
# 10A. Raw binned GC3 plots
################################################################################

p_gc3star_bin <- make_raw_bin_plot(
  df = gene_gc,
  yvar = "GC3_star",
  ylab_expr = expression(GC3^"*"),
  cor_obj = cor_gc3star,
  fill_col = "#D6604D",
  panel_label = "A"
)

p_gc3obs_bin <- make_raw_bin_plot(
  df = gene_gc,
  yvar = "GC3_obs",
  ylab_expr = "Observed GC3",
  cor_obj = cor_gc3obs,
  fill_col = "#4393C3",
  panel_label = "B"
)

label_gc3_eq <- paste0(
  "\u03c1 = ",
  signif(cor_gc3_obs_star$rho, 2),
  "; p ",
  format_p_plain(cor_gc3_obs_star$p)
)

p_gc3_equilibrium <- ggplot(gene_gc, aes(x = GC3_obs, y = GC3_star)) +
  geom_point(alpha = 0.25, size = 1, color = "grey40") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
  theme_classic2() +
  labs(
    x = "Observed GC3",
    y = expression(GC3^"*")
  ) +
  theme(
    axis.text = element_text(face = "bold", size = 10),
    axis.title = element_text(size = 10, face = "bold"),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1)
  ) +
  annotate(
    "text",
    x = -Inf,
    y = Inf,
    hjust = -0.05,
    vjust = 1.5,
    fontface = "bold",
    size = 3.2,
    label = label_gc3_eq
  ) +
  ggtitle("C")

Figure3_gc <- egg::ggarrange(
  p_gc3star_bin,
  p_gc3obs_bin,
  p_gc3_equilibrium,
  nrow = 1
)

Figure3_gc

ggsave(
  filename = file.path(fig_dir, "Figure3_GC3_no_b_revised.pdf"),
  plot = Figure3_gc,
  width = 9,
  height = 3,
  device = cairo_pdf
)

################################################################################
# Supplementary figure: individual CDS-level GC3 observations
################################################################################

p_gc3star_raw <- make_raw_point_plot(
  df = gene_gc,
  yvar = "GC3_star",
  ylab_expr = expression(GC3^"*"),
  cor_obj = cor_gc3star,
  point_col = "#D6604D",
  panel_label = "A"
)

p_gc3obs_raw <- make_raw_point_plot(
  df = gene_gc,
  yvar = "GC3_obs",
  ylab_expr = "Observed GC3",
  cor_obj = cor_gc3obs,
  point_col = "#4393C3",
  panel_label = "B"
)

Supplementary_Figure_gc3_raw <- egg::ggarrange(
  p_gc3star_raw,
  p_gc3obs_raw,
  nrow = 1
)

Supplementary_Figure_gc3_raw

ggsave(
  filename = file.path(
    fig_dir,
    "Supplementary_Figure_CDS_RR_GC3_individual_points.pdf"
  ),
  plot = Supplementary_Figure_gc3_raw,
  width = 6,
  height = 3,
  device = cairo_pdf
)

################################################################################
# 10B. Mean ± SE GC3 plots + smoother from raw data
################################################################################

gc3star_bin_summary <- summarise_by_rr_bin(gene_gc, "GC3_star")
gc3obs_bin_summary  <- summarise_by_rr_bin(gene_gc, "GC3_obs")

p_gc3star_mean <- make_mean_bin_plot(
  summary_df = gc3star_bin_summary,
  raw_df = gene_gc,
  yvar = "GC3_star",
  ylab_expr = expression(GC3^"*"),
  cor_obj = cor_gc3star,
  line_col = "#D6604D",
  fill_col = "#D6604D",
  panel_label = "A",
  add_line = FALSE
)

p_gc3obs_mean <- make_mean_bin_plot(
  summary_df = gc3obs_bin_summary,
  raw_df = gene_gc,
  yvar = "GC3_obs",
  ylab_expr = "Observed GC3",
  cor_obj = cor_gc3obs,
  line_col = "#4393C3",
  fill_col = "#4393C3",
  panel_label = "B",
  add_line = FALSE
)

p_gc3_equilibrium_mean <- p_gc3_equilibrium + ggtitle("C")

Figure3_gc_mean <- egg::ggarrange(
  p_gc3star_mean,
  p_gc3obs_mean,
  p_gc3_equilibrium_mean,
  nrow = 1
)

Figure3_gc_mean

ggsave(
  filename = file.path(fig_dir, "Figure3_GC3_no_b_mean_SE_with_smooth.pdf"),
  plot = Figure3_gc_mean,
  width = 9,
  height = 3,
  device = cairo_pdf
)


        
dev.print(pdf, "~/sciebo/Postdoc/collabs/pogo/Pcal3.1/linkageMapping/analyses/gBGC/Figure3_gBGC.pdf", height=3, width=6.5)
```

---
