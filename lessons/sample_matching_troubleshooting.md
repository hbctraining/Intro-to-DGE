---
title: "Matching samples: a worked example and troubleshooting guide"
author: "Gonzalo Villarino"
---

## Why do sample names matter?

Your count matrix tells you how many counts belong to each gene in each sample. Your metadata table tells you what those samples are: for example, control or treated. **The sample names connect the counts to the correct biological information.** Matching the number of samples is not enough; the names and their order must agree.

This optional worked example accompanies the [count normalization lesson](02_DGE_count_normalization.md#1-match-the-metadata-and-counts-data). It uses base R only, so you can run it without installing additional packages. It does not run DESeq2.

The tables below are **invented teaching data**, not experimental results. This exercise checks sample matching, not whether an experiment has enough replication or an appropriate design for differential expression analysis.

## 1. Look at the two tables

Copy this code into a new R script and run it:

```r
toy_counts <- matrix(
  c(50, 90, 20,
    61, 82, 28,
    110, 87, 12,
    125, 95, 15),
  nrow = 3,
  dimnames = list(
    c("gene1", "gene2", "gene3"),
    c("control_1", "control_2", "treated_1", "treated_2")
  )
)

toy_meta <- data.frame(
  condition = c("treated", "control", "treated", "control"),
  row.names = c("treated_2", "control_1", "treated_1", "control_2")
)

toy_counts
toy_meta
```

The count matrix has **genes in rows and samples in columns**. The metadata has **samples in rows**. Both describe the same four samples, but their order differs:

| Position | Count-matrix column | Metadata row |
| --- | --- | --- |
| 1 | control_1 | treated_2 |
| 2 | control_2 | control_1 |
| 3 | treated_1 | treated_1 |
| 4 | treated_2 | control_2 |

Do not fix this by replacing the metadata row names with the count-matrix column names. That would rename samples without moving their biological information, attaching the wrong condition to some samples.

## 2. Check the names before changing the order

First check for missing, empty, or duplicate identifiers. A duplicate makes matching ambiguous. Spaces and spelling also matter: `control_1` and `control_1 ` are different identifiers.

```r
count_samples <- colnames(toy_counts)
meta_samples <- rownames(toy_meta)

if (is.null(count_samples) || is.null(meta_samples) ||
    anyNA(count_samples) || anyNA(meta_samples) ||
    any(!nzchar(trimws(count_samples))) || any(!nzchar(trimws(meta_samples)))) {
  stop("Sample names must be present and non-empty in both tables.")
}

if (anyDuplicated(count_samples) || anyDuplicated(meta_samples)) {
  stop("Sample names must be unique in each table. Check for duplicate identifiers.")
}

missing_from_meta <- setdiff(count_samples, meta_samples)
extra_in_meta <- setdiff(meta_samples, count_samples)

missing_from_meta
extra_in_meta

if (length(missing_from_meta) > 0 || length(extra_in_meta) > 0) {
  stop("Sample names differ. Inspect missing_from_meta and extra_in_meta before continuing.")
}
```

For this example, both printed results are `character(0)`: there are no names missing from either table. The checks stop with an error if a problem is found. An error here is useful: it prevents proceeding with unmatched samples.

`setdiff(x, y)` means “show me the names in `x` that are absent from `y`.” Checking both directions catches a sample that is absent from the metadata and an extra metadata row with no count data. Checking membership with `%in%` in only one direction does not catch both situations.

## 3. Reorder metadata by sample name

Once the identifiers match, `match()` finds each count-matrix sample in the metadata and returns its row position. Use those positions to select metadata rows in the same order:

```r
metadata_order <- match(count_samples, rownames(toy_meta))
toy_meta <- toy_meta[metadata_order, , drop = FALSE]

identical(colnames(toy_counts), rownames(toy_meta))
stopifnot(identical(colnames(toy_counts), rownames(toy_meta)))

toy_meta
table(toy_meta$condition)
```

The first result should be `TRUE`. `stopifnot()` stops the script if its check is not true. The reordered metadata should now be:

| Sample | condition |
| --- | --- |
| control_1 | control |
| control_2 | control |
| treated_1 | treated |
| treated_2 | treated |

The final `table()` displays the condition labels and sample numbers. Check them against your experimental records. A typo such as `treated ` can create an unintended group, and a correctly spelled but biologically swapped label cannot be detected by matching names alone.

`drop = FALSE` keeps the result as a data frame even when metadata has only one column. We reordered the metadata rather than the counts. For a `tximport` object, this also avoids reordering its count matrix while accidentally leaving its other sample-indexed matrices in a different order.

## If a check fails

| What you see | What to check |
| --- | --- |
| A name in `missing_from_meta` | Is a metadata row missing? Is the name spelled differently, or does it have an extra space or a filename suffix? |
| A name in `extra_in_meta` | Does the metadata include an excluded sample, or is that sample missing from the count data? Resolve the intended analysis sample set before subsetting. |
| A duplicate-identifier error | Were two files given the same sample name? If they are technical replicates, decide how to handle them before using this example; do not rename them arbitrarily. |
| Unexpected condition labels or sample numbers | Compare the sample sheet to your laboratory records. Matching identifiers does not validate the biological annotations. |

Do not silently discard unmatched samples or use `make.unique()` to hide duplicates. Determine what each row or column represents first. If names were altered during import, inspect the original headers and import settings rather than guessing their replacements.

## Apply the idea to the workshop

Practice with the toy objects first; these do not change the workshop data.

When you are ready to work with the workshop data, use `txi$counts` in place of `toy_counts` and `meta` in place of `toy_meta`. Run the identifier checks first. After confirming matching identifiers, reorder `meta` rows to the order of `colnames(txi$counts)` and check with `identical()` before creating the DESeq2 object.

Return to [creating the DESeq2 object](02_DGE_count_normalization.md#2-create-deseq2-object). These checks cover identifiers and ordering only; they do not check count quality, normalization, batch effects, or the statistical design.

---

**Contribution:** Gonzalo Villarino added this sample-matching worked example. The surrounding RNA-seq course and its analysis workflow were developed by the [Harvard Chan Bioinformatics Core teaching team](https://hbctraining.github.io/Intro-to-DGE/#citation); this contribution does not claim authorship of their materials or the DESeq2 method. It is provided under the course's [CC BY 4.0 license](https://creativecommons.org/licenses/by/4.0/).
