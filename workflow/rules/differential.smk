# ---------------------------------------------------------------------------
# differential.smk: per-arm modelling and dynamic-feature selection.
#
# Both rules fan out over the `arm` wildcard. Each arm is fitted separately
# against the baseline libraries it shares with the others, which is why
# arm_samples() rather than a group filter decides the columns.
# ---------------------------------------------------------------------------


rule differential:
    """Fit one model per arm: LRT over time, per-timepoint Wald contrasts, or none."""
    input:
        sources=r_sources(),
        dds=P("obj_dds"),
        transformed=P("obj_transformed"),
    output:
        obj=P("obj_differential"),
    params:
        samples=lambda w: arm_samples(w.arm),
        tracked=settings("differential.method", "differential.design", "differential.reduced",
                          *(["differential.fdr"] if config["differential"]["method"] == "wald_union" else [])),
    log:
        f"{OUT}/logs/differential_{{arm}}.log",
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/05_differential.R"


rule select_dynamic:
    """Apply both gates: significance, and a floor on the range of timepoint means."""
    input:
        sources=r_sources(),
        obj=P("obj_differential"),
    output:
        results=P("differential"),
    params:
        tracked=settings("differential.fdr", "differential.min_range",
                          "differential.min_contrasts", "differential.top_n"),
    log:
        f"{OUT}/logs/select_dynamic_{{arm}}.log",
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/06_select_dynamic.R"
