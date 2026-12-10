"""
analysis_PSM_gene_selection.py: selection thresholds, KEGG membership of candidate genes, and paired expression tests (Comment #2-3; analyses E1-E2; questions Q1, Q2, Q6, Q7)
"""
import argparse
import itertools
import tarfile
import numpy
import pandas
import scipy.stats
import revision00

psm = revision00.psm_column
precancer_stage = "Precancer"
primary_stage = "Primary"


def select_genes(table: pandas.DataFrame, r_threshold: float, slope_threshold: float, log_slope: bool) -> set:
    """
    select_genes: positive precancer genes minus genes that pass the same rule in the primary tumor (rule of get_enrichment_enrichr_MSP_2.py)
    """
    def passing(stage: str) -> set:
        slope = numpy.log10(table[f"{stage}-{psm}-slope"].abs()) if log_slope else table[f"{stage}-{psm}-slope"]
        return set(table.loc[(table[f"{stage}-{psm}-r"] > r_threshold) & (slope > slope_threshold)].index)

    return passing(stage=precancer_stage) - passing(stage=primary_stage)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()

    parser.add_argument("deg", help="DEG-MSP TSV file (input of get_enrichment_enrichr_MSP_2.py)", type=str)
    parser.add_argument("enrichment", help="Enrichment TAR file (output of get_enrichment_enrichr_MSP_2.py)", type=str)
    parser.add_argument("expression", help="Gene expression TSV file (genes x samples)", type=str)
    parser.add_argument("psm", help="Mutation Shared Proportion TSV file", type=str)
    parser.add_argument("output", help="Output XLSX file", type=str)
    parser.add_argument("--genes", help="Candidate genes", type=str, nargs="+", default=["RRM2", "TIMMDC1"])
    parser.add_argument("--r", help="r threshold used in the code", type=float, default=0.4)
    parser.add_argument("--slope", help="Slope threshold used in the code", type=float, default=7.5)
    parser.add_argument("--expected-patients", help="Stop unless this many patients have PSM (0: no check)", type=int, default=0)

    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--SQC", help="Get SQC patient only", action="store_true", default=False)
    group.add_argument("--ADC", help="Get ADC patient only", action="store_true", default=False)

    args = parser.parse_args()

    if not args.deg.endswith(".tsv"):
        raise ValueError("DEG must end with .TSV!!")
    elif not args.enrichment.endswith(".tar"):
        raise ValueError("Enrichment must end with .TAR!!")
    elif not args.output.endswith(".xlsx"):
        raise ValueError("Output must end with .XLSX!!")

    data = revision00.read_psm_table(filename=args.psm, histology="SQC" if args.SQC else "ADC", expected_patients=args.expected_patients)

    deg_data = pandas.read_csv(filepath_or_buffer=args.deg, sep="\t", index_col=0)
    deg_data = deg_data.loc[[gene for gene in deg_data.index if not str(gene).startswith("MT-")]]

    # E2 (Q1): how many genes and which candidates pass each version of the rule
    rules = [("Code default (r > 0.4, slope > 7.5)", args.r, args.slope, False), ("Methods text (r > 0.5, log10|slope| > 7.5)", 0.5, 7.5, True), ("Mixed (r > 0.5, slope > 7.5)", 0.5, args.slope, False), ("Mixed (r > 0.4, log10|slope| > 7.5)", args.r, 7.5, True)]
    e2_rows = list()
    for name, r_threshold, slope_threshold, log_slope in rules:
        selected = select_genes(table=deg_data, r_threshold=r_threshold, slope_threshold=slope_threshold, log_slope=log_slope)
        e2_rows.append({"Rule": name, "Genes selected": len(selected)} | {f"{gene} selected": gene in selected for gene in args.genes})
    e2 = pandas.DataFrame(data=e2_rows)
    e2_genes = deg_data.loc[[gene for gene in args.genes if gene in deg_data.index], [f"{stage}-{psm}-{value}" for stage, value in itertools.product([precancer_stage, primary_stage], ["r", "slope"])]].reset_index()

    # E1 (Q2): KEGG membership among the significant pathways of the positive gene set
    positive_genes = select_genes(table=deg_data, r_threshold=args.r, slope_threshold=args.slope, log_slope=False)
    member = f"{precancer_stage}-{psm}-noMT-Up.tsv"
    with tarfile.open(name=args.enrichment, mode="r") as tar:
        pathway_data = pandas.read_csv(filepath_or_buffer=tar.extractfile(member=member), sep="\t")
    pathway_data = pathway_data.loc[pathway_data["Term name"].notna()].copy()
    pathway_data["Genes"] = [set(str(genes).split(sep=",")) for genes in pathway_data["Overlapping genes"]]
    for gene in args.genes:
        pathway_data[f"Contains {gene}"] = [gene in genes for genes in pathway_data["Genes"]]

    e1_genes = pandas.DataFrame(data=[{"Gene": gene, "Significant pathways": int(sum(gene in genes for genes in pathway_data["Genes"])), "Pathway names": "; ".join(pathway_data.loc[[gene in genes for genes in pathway_data["Genes"]], "Term name"])} for gene in sorted(positive_genes)])
    e1_genes["Rank (by pathway count)"] = e1_genes["Significant pathways"].rank(method="min", ascending=False).astype(dtype=int)
    e1_genes = e1_genes.sort_values(by=["Rank (by pathway count)", "Gene"])
    overlap_genes = set().union(*pathway_data["Genes"])  # set.union takes variadic *others
    e1_check = pandas.DataFrame(data=[{"Item": "Positive genes recomputed", "Value": len(positive_genes)}, {"Item": "Significant pathways in TAR", "Value": pathway_data.shape[0]}, {"Item": "Overlap genes outside the recomputed set", "Value": ",".join(sorted(overlap_genes - positive_genes))}])
    e1_pathways = pathway_data.drop(columns=["Genes"])

    # Q6-Q7: precancer vs primary expression within PSM groups, paired (Wilcoxon signed-rank) and unpaired (Mann-Whitney U)
    expression_data = pandas.read_csv(filepath_or_buffer=args.expression, sep="\t", index_col=0).T
    paired = data.loc[data["Precancer RNA sample"].isin(expression_data.index) & data["Primary RNA sample"].isin(expression_data.index)].copy()
    paired["RNA quartile"] = revision00.quartile_groups(values=paired[psm]) if (paired.shape[0] >= 4) else "NA"

    q7_rows = list()
    groupings = [("All paired patients", "All", paired.index), ("Quartiles of all patients", "Q1 (PSM-H)", paired.loc[(paired["PSM quartile"] == "Q1")].index), ("Quartiles of all patients", "Q4 (PSM-L)", paired.loc[(paired["PSM quartile"] == "Q4")].index), ("Quartiles of RNA-paired patients", "Q1 (PSM-H)", paired.loc[(paired["RNA quartile"] == "Q1")].index), ("Quartiles of RNA-paired patients", "Q4 (PSM-L)", paired.loc[(paired["RNA quartile"] == "Q4")].index)]
    for gene, (boundary, group_name, patients) in itertools.product(args.genes, groupings):
        precancer_values = expression_data.loc[paired.loc[patients, "Precancer RNA sample"], gene].to_numpy(dtype=float)
        primary_values = expression_data.loc[paired.loc[patients, "Primary RNA sample"], gene].to_numpy(dtype=float)
        row = {"Gene": gene, "Quartile boundary": boundary, "Group": group_name, "Pairs": len(patients), "Median precancer - primary": numpy.median(a=precancer_values - primary_values) if len(patients) else numpy.nan}
        if (len(patients) >= 2) and numpy.any(a=precancer_values != primary_values):
            row["Wilcoxon signed-rank p (paired)"] = scipy.stats.wilcoxon(x=precancer_values, y=primary_values).pvalue
            row["Mann-Whitney U p (unpaired)"] = scipy.stats.mannwhitneyu(x=precancer_values, y=primary_values, alternative="two-sided").pvalue
        q7_rows.append(row)
    q7 = pandas.DataFrame(data=q7_rows)

    for name, table in [("E2", e2), ("E2 genes", e2_genes), ("E1 check", e1_check), ("Q7", q7)]:
        print(name)
        print(table.to_string())
    print(e1_genes.head(n=20).to_string())

    revision00.write_excel(sheets={"E2 rules": e2, "E2 candidate values": e2_genes, "E1 check": e1_check, "E1 genes": e1_genes, "E1 pathways": e1_pathways, "Q6-Q7 paired tests": q7}, filename=args.output)
