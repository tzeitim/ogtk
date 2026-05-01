"""Per-UMI intBC assignment with chimera-aware filtering.

Each UMI carries reads with extracted intBCs (`intbc` column from
`parsed_reads.arrow`). For each UMI:

  1. Restrict to reads with `intbc != null`.
  2. Count votes per distinct intBC.
  3. Pick the dominant intBC `b*`.
  4. Apply a multi-gate acceptance:
     - Read support: ≥ `min_read_support` reads agree on `b*`.
     - Margin: posterior log-margin over runner-up ≥ `decision_threshold`,
       or `|C_g| = 1` (auto-pass).
     - Chimera filter: `p_chimera_umi ≤ p_chimera_max`. Reject the entire
       UMI if its consensus pattern is chimera-suspect.

The per-UMI noise model (extraction error `q`) lets us write the count vote
as a posterior over `b ∈ C_g` with a Laplace-smoothed marginal `intbc_marginal`.
"""

from __future__ import annotations

import polars as pl


def fit_intbc_marginal(
    reads_ldf: pl.LazyFrame,
    alpha: float = 1.0,
) -> pl.DataFrame:
    """Laplace-smoothed marginal frequency of each intBC across the population."""
    counts = (
        reads_ldf
        .filter(pl.col("intbc").is_not_null())
        .group_by("intbc")
        .agg(pl.len().alias("count"))
        .collect()
    )
    K = counts.height
    total = counts["count"].sum() + alpha * K
    return counts.with_columns(
        ((pl.col("count") + alpha) / total).alias("frequency")
    )


def score_intbc_per_umi(
    reads_ldf: pl.LazyFrame,
    umi_chimera_scores: pl.DataFrame,
    intbc_marginal: pl.DataFrame,
    group_cols: tuple[str, ...] = ("sbc", "umi"),
    q: float = 0.01,
    decision_threshold: float = 2.0,
    min_read_support: int = 2,
    p_chimera_max: float = 0.5,
) -> pl.DataFrame:
    """Per-UMI intBC posterior with chimera-aware UMI-level filter.

    `umi_chimera_scores` is the output of `combine_chimera_score` and supplies
    `(sbc, umi, p_chimera)`.

    Returns one row per UMI with columns:
      sbc, umi, intbc_assigned, intbc_posterior, intbc_log_margin,
      intbc_n_supporting_reads, intbc_n_distinct_candidates,
      intbc_low_support, p_chimera, reason.
    """
    eps = 1e-9
    K_intbc = intbc_marginal.height
    uniform_p = 1.0 / max(K_intbc, 1)

    marginal_lookup = intbc_marginal.lazy().select(
        [pl.col("intbc"), pl.col("frequency").alias("intbc_marginal")]
    )

    reads = (
        reads_ldf
        .filter(pl.col("intbc").is_not_null())
        .select(list(group_cols) + ["intbc"])
        .join(marginal_lookup, on="intbc", how="left")
        .with_columns(pl.col("intbc_marginal").fill_null(uniform_p))
    )

    # Vote counts per (umi, candidate intbc).
    vote_counts = (
        reads
        .group_by(list(group_cols) + ["intbc"])
        .agg(pl.len().alias("n_reads_for_b"))
        .rename({"intbc": "candidate_b"})
    )

    candidate_priors = (
        marginal_lookup
        .rename({"intbc": "candidate_b", "intbc_marginal": "candidate_prior"})
    )

    # Per-UMI total reads with intBC and the marginal-uniform mass for b.
    per_umi_total = (
        reads
        .group_by(list(group_cols))
        .agg(pl.len().alias("n_reads_with_intbc"))
    )

    # Likelihood of seeing a count `n_reads_for_b` reads matching b out of
    # `n_reads_with_intbc` total, under a noise model:
    #   P(read y_r = b | b is true) = 1 - q + q * uniform
    #   P(read y_r != b | b is true) = q * (K - 1) / K  (sampled away from b)
    # Log-likelihood (binomial form, ignoring the binomial coefficient):
    #   n_match * log(p_match) + (n_total - n_match) * log(1 - p_match)
    p_match = (1.0 - q) + q * uniform_p
    log_p_match = pl.lit(p_match).log()
    log_p_mismatch = pl.lit(1.0 - p_match).log()

    cand = (
        per_umi_total
        .join(vote_counts, on=list(group_cols), how="left")
        .with_columns(
            pl.col("n_reads_for_b").fill_null(0),
        )
        .with_columns(
            (pl.col("n_reads_for_b") * log_p_match
             + (pl.col("n_reads_with_intbc") - pl.col("n_reads_for_b")) * log_p_mismatch
            ).alias("log_lik")
        )
        .join(candidate_priors, on="candidate_b", how="left")
        .with_columns(pl.col("candidate_prior").fill_null(uniform_p))
        .with_columns(
            (pl.col("log_lik") + pl.col("candidate_prior").log()).alias("log_post_unnorm")
        )
    )

    cand = cand.collect()

    ranked = (
        cand
        .sort(list(group_cols) + ["log_post_unnorm"], descending=[False] * len(group_cols) + [True])
        .group_by(list(group_cols), maintain_order=True)
        .agg(
            pl.col("candidate_b").alias("ranked_candidates"),
            pl.col("log_post_unnorm").alias("ranked_log_post"),
            pl.col("n_reads_for_b").alias("ranked_support"),
            pl.col("n_reads_with_intbc").first().alias("n_reads_with_intbc"),
        )
    )

    summary = ranked.with_columns(
        pl.col("ranked_candidates").list.len().alias("intbc_n_distinct_candidates"),
        pl.col("ranked_candidates").list.first().alias("b_star"),
        pl.col("ranked_log_post").list.first().alias("log_post_best"),
        pl.col("ranked_support").list.first().alias("n_supporting_best"),
        pl.when(pl.col("ranked_log_post").list.len() >= 2)
        .then(pl.col("ranked_log_post").list.get(1))
        .otherwise(None)
        .alias("log_post_runner_up"),
    ).with_columns(
        pl.when(pl.col("log_post_runner_up").is_null())
        .then(float("inf"))
        .otherwise(pl.col("log_post_best") - pl.col("log_post_runner_up"))
        .alias("log_margin"),
    )

    chimera_lookup = umi_chimera_scores.select(list(group_cols) + ["p_chimera"])
    summary = summary.join(chimera_lookup, on=list(group_cols), how="left").with_columns(
        pl.col("p_chimera").fill_null(0.0)
    )

    accepted = summary.with_columns(
        (pl.col("log_margin") >= decision_threshold).alias("margin_pass"),
        (pl.col("n_supporting_best") >= min_read_support).alias("support_pass"),
        (pl.col("p_chimera") <= p_chimera_max).alias("chimera_pass"),
    ).with_columns(
        (pl.col("margin_pass") & pl.col("support_pass") & pl.col("chimera_pass")).alias("accept")
    ).with_columns(
        pl.when(pl.col("accept"))
        .then(pl.col("b_star"))
        .otherwise(None)
        .alias("intbc_assigned"),
        pl.when(pl.col("accept"))
        .then(pl.lit(""))
        .when(~pl.col("chimera_pass"))
        .then(pl.lit("chimeric_umi"))
        .when(~pl.col("support_pass") & ~pl.col("margin_pass"))
        .then(pl.lit("low_support_and_margin"))
        .when(~pl.col("support_pass"))
        .then(pl.lit("low_support"))
        .otherwise(pl.lit("low_margin"))
        .alias("reason"),
        (~pl.col("support_pass")).alias("intbc_low_support"),
    )

    return accepted.select(
        list(group_cols)
        + [
            "intbc_assigned",
            pl.col("log_post_best").alias("intbc_posterior"),
            pl.col("log_margin").alias("intbc_log_margin"),
            pl.col("n_supporting_best").alias("intbc_n_supporting_reads"),
            "intbc_n_distinct_candidates",
            "intbc_low_support",
            "p_chimera",
            "reason",
            "n_reads_with_intbc",
        ]
    )
