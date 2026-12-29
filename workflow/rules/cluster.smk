# ---------------------------------------------------------------------------
# cluster.smk: trajectory clustering and trajectory-class assignment.
# ---------------------------------------------------------------------------


rule cluster:
    """Group dynamic features by trajectory shape, one run per arm.

    cluster.method picks degPatterns or k-means. Caches the result,
    including the full DEGreport object when degPatterns ran, so that
    re-running superclusters, annotation or figures never re-enters the
    clusterer, which is the expensive step by a wide margin.
    """
    input:
        sources=r_sources(),
        engine=os.path.join(workflow.basedir, "..", "timecoursePatterns", "R", "fit.R"),
        transformed=P("obj_transformed") if config["cluster"]["method"] == "degpatterns" else [],
        diff_obj=P("obj_differential"),
        results=P("differential"),
    output:
        obj=P("obj_cluster"),
        qc=P("assignment_qc"),
        selection=P("cluster_selection"),
    params:
        tracked=settings("cluster"),
    log:
        f"{OUT}/logs/cluster_{{arm}}.log",
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/07_cluster.R"


rule superclusters:
    """Collapse clusters into named trajectory classes, and split one of them.

    Emits the dendrogram fit and a k-selection diagnostic whatever the
    assignment method is, so the cut that was taken can be checked against
    the cut that was not.
    """
    input:
        sources=r_sources("classify"),
        obj=P("obj_cluster"),
        **({"features": config["input"]["features"]} if REGION_MODE else {}),
    output:
        clusters=P("clusters"),
        profiles=P("cluster_profiles"),
        sizes=P("supercluster_sizes"),
        kdiag=P("kdiag"),
        fit=P("obj_supercluster"),
    params:
        tracked=settings("superclusters", "cluster.seed"),
    log:
        f"{OUT}/logs/superclusters_{{arm}}.log",
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/08_superclusters.R"


rule figures:
    """Every per-arm figure.

    Track every panel so a missing format is regenerated.
    """
    input:
        sources=r_sources("theme", "plots"),
        cluster_obj=P("obj_cluster"),
        fit=P("obj_supercluster"),
        results=P("differential"),
        transformed=P("obj_transformed"),
        dds=P("obj_dds"),
    output:
        flag=P("fig_flag"),
        panels=arm_figures(),
    params:
        tracked=settings("figures", "input.time_unit", "superclusters.method",
                          "superclusters.k", "superclusters.h", "cluster.method"),
    log:
        f"{OUT}/logs/figures_{{arm}}.log",
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/10_figures.R"
