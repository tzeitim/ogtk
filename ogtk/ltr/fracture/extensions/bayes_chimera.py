"""bayes_chimera extension — per-(cell, intBC) chimera scoring + alleles_pl annotation.

Wraps the production `pipeline.bayes_chimera` module in the extension framework.
Two steps:
  - `score`            — compute per-(cell, intBC) `validated_match_fraction` (vmf)
                         and `canonical_fraction`, save to parquet.
  - `annotate_alleles` — join scores onto `alleles_pl.parquet`; optionally drop
                         rows below `vmf_threshold`.

The bulk reference is built externally — typically once per project — using
`build_bulk_reference_cli` (see this module) or by directly invoking
`pipeline.bayes_chimera.build_per_intbc_reference` and
`merge_per_intbc_references`. The resulting `validated_per_intbc.parquet` is
configured into this extension via `bulk_reference_path`.

Usage example (extension YAML):

    extensions:
      - bayes_chimera
      - cassiopeia_petracer

    extension_steps:
      bayes_chimera:
        - score
        - annotate_alleles

    extension_config:
      bayes_chimera:
        cassette_type: 5mer
        chain_strategy: graph_max_weight     # default
        bulk_reference_path: /path/to/validated_per_intbc.parquet
        vmf_threshold: 0.3                   # null = annotate only, no filter
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from pathlib import Path
from typing import Optional, Type

import polars as pl

from ..pipeline.types import StepResults, FractureXp
from ..pipeline import bayes_chimera as bc
from .base import PostProcessorExtension
from .config import ExtensionConfig
from .registry import extension_registry


@dataclass
class BayesChimeraConfig(ExtensionConfig):
    cassette_type: str = "5mer"
    chain_strategy: str = bc.DEFAULT_STRATEGY        # graph_max_weight
    bulk_reference_path: Optional[str] = None        # required for `score`
    vmf_threshold: Optional[float] = None            # None → annotate only, no filter
    intbc_col_in_reads: str = "intbc_assigned"
    intbc_col_in_alleles: str = "intBC"
    cellbc_col_in_alleles: str = "cellBC"
    alleles_input_basename: str = "alleles_pl"       # input table to annotate


class BayesChimeraStep(Enum):
    SCORE = "score"
    ANNOTATE_ALLELES = "annotate_alleles"


def _scan_parsed_reads(workdir: Path) -> pl.LazyFrame | None:
    """Return a lazy scan of `parsed_reads.arrow` (preferred) or `.parquet`."""
    arrow = workdir / "parsed_reads.arrow"
    parquet = workdir / "parsed_reads.parquet"
    if arrow.exists():
        return pl.scan_ipc(arrow)
    if parquet.exists():
        return pl.scan_parquet(parquet)
    return None


class BayesChimeraExtension(PostProcessorExtension):
    """Score (cell, intBC) pairs against a per-intBC validated bulk reference."""

    xp: FractureXp
    config: BayesChimeraConfig

    def get_config_class(self) -> Type[ExtensionConfig]:
        return BayesChimeraConfig

    @property
    def name(self) -> str:
        return "bayes_chimera"

    def process(self, contigs_path: Path) -> StepResults:
        cfg = self.config
        workdir = contigs_path.parent
        results: dict[str, str] = {}
        metrics: dict[str, float | int] = {}

        scores_path = workdir / "bayes_chimera_scores.parquet"
        annotated_path = workdir / f"{cfg.alleles_input_basename}_chimera_annotated.parquet"

        # ============== SCORE ==============
        if self.should_run_step(BayesChimeraStep.SCORE.value):
            self.xp.logger.info("[bayes_chimera] running score step")
            if cfg.bulk_reference_path is None:
                raise ValueError(
                    "bayes_chimera.score requires extension_config.bayes_chimera.bulk_reference_path"
                )
            ref_path = Path(cfg.bulk_reference_path)
            if not ref_path.exists():
                raise FileNotFoundError(f"bulk reference not found: {ref_path}")
            ref = pl.read_parquet(ref_path)
            self.xp.logger.info(
                f"[bayes_chimera] loaded reference: {ref.height:,} entries, "
                f"{ref['intbc'].n_unique():,} intBCs"
            )

            pr = _scan_parsed_reads(workdir)
            asm_path = workdir / "intermediate" / "assembled_debug.parquet"
            if pr is None or not asm_path.exists():
                raise FileNotFoundError(
                    f"required inputs missing in {workdir}: parsed_reads + intermediate/assembled_debug.parquet"
                )

            cons = bc.aggregate_chain_per_cell_intbc(
                pr, pl.scan_parquet(asm_path),
                cassette_type=cfg.cassette_type,
                strategy=cfg.chain_strategy,
                bulk_reference=ref if cfg.chain_strategy == "viterbi_with_prior" else None,
                intbc_col=cfg.intbc_col_in_reads,
            )
            scores = bc.score_per_pair(cons, ref, cassette_type=cfg.cassette_type)
            scores.write_parquet(scores_path)
            self.xp.logger.io(f"[bayes_chimera] wrote {scores_path}  (n_pairs = {scores.height:,})")
            results["bayes_chimera_scores"] = str(scores_path)
            metrics["bayes_chimera_n_pairs"] = scores.height
            metrics["bayes_chimera_mean_vmf"] = float(scores["validated_match_fraction"].mean() or 0.0)
            metrics["bayes_chimera_frac_high_confidence"] = float(
                scores.filter(pl.col("validated_match_fraction") >= 0.99).height
                / max(scores.height, 1)
            )

        # ============== ANNOTATE_ALLELES ==============
        if self.should_run_step(BayesChimeraStep.ANNOTATE_ALLELES.value):
            self.xp.logger.info("[bayes_chimera] running annotate_alleles step")
            alleles_path = workdir / f"{cfg.alleles_input_basename}.parquet"
            if not alleles_path.exists():
                raise FileNotFoundError(f"alleles input not found: {alleles_path}")
            scores = pl.read_parquet(scores_path)
            alleles = pl.read_parquet(alleles_path)
            annotated = bc.annotate_alleles(
                scores, alleles,
                vmf_threshold=cfg.vmf_threshold,
                cellbc_col=cfg.cellbc_col_in_alleles,
                intbc_col=cfg.intbc_col_in_alleles,
            )
            annotated.write_parquet(annotated_path)
            n_in = alleles.height
            n_out = annotated.height
            self.xp.logger.io(
                f"[bayes_chimera] wrote {annotated_path}  "
                f"({n_out:,} of {n_in:,} alleles retained = {100*n_out/max(n_in,1):.1f}%)"
            )
            results["bayes_chimera_annotated_alleles"] = str(annotated_path)
            metrics["bayes_chimera_alleles_retained"] = n_out
            metrics["bayes_chimera_allele_retention"] = n_out / max(n_in, 1)

        return StepResults(results=results, metrics=metrics)


extension_registry.register(BayesChimeraExtension)
