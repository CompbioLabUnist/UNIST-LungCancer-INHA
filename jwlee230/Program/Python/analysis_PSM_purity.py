"""
analysis_PSM_purity.py: PSM, tumor purity, and bulk RNA-seq cell composition (Comment #1-7; analyses B1-B3)
"""
import argparse
import itertools
import pandas
import revision00

if __name__ == "__main__":
    parser = argparse.ArgumentParser()

    parser.add_argument("psm", help="Mutation Shared Proportion TSV file", type=str)
    parser.add_argument("sequenza", help="Sequenza sample TSV file (Cellularity, Ploidy)", type=str)
    parser.add_argument("expression", help="Gene expression TSV file (genes x samples)", type=str)
    parser.add_argument("deconvolution", help="Deconvolution TSV file (samples x cell types)", type=str)
    parser.add_argument("output", help="Output XLSX file", type=str)
    parser.add_argument("--genes", help="Genes to test", type=str, nargs="+", default=["RRM2", "TIMMDC1"])
    parser.add_argument("--expected-patients", help="Stop unless this many patients have PSM (0: no check)", type=int, default=0)

    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--SQC", help="Get SQC patient only", action="store_true", default=False)
    group.add_argument("--ADC", help="Get ADC patient only", action="store_true", default=False)

    args = parser.parse_args()

    if not args.psm.endswith(".tsv"):
        raise ValueError("PSM must end with .TSV!!")
    elif not args.sequenza.endswith(".tsv"):
        raise ValueError("Sequenza must end with .TSV!!")
    elif not args.expression.endswith(".tsv"):
        raise ValueError("Expression must end with .TSV!!")
    elif not args.deconvolution.endswith(".tsv"):
        raise ValueError("Deconvolution must end with .TSV!!")
    elif not args.output.endswith(".xlsx"):
        raise ValueError("Output must end with .XLSX!!")

    psm = revision00.psm_column
    data = revision00.read_psm_table(filename=args.psm, histology="SQC" if args.SQC else "ADC", expected_patients=args.expected_patients)

    sequenza_data = pandas.read_csv(filepath_or_buffer=args.sequenza, sep="\t", index_col=0)
    expression_data = pandas.read_csv(filepath_or_buffer=args.expression, sep="\t", index_col=0).T
    deconvolution_data = pandas.read_csv(filepath_or_buffer=args.deconvolution, sep="\t", index_col=0)
    cell_types = [cell for cell in deconvolution_data.columns if deconvolution_data[cell].nunique() > 1]

    missing_genes = sorted(set(args.genes) - set(expression_data.columns))
    if missing_genes:
        raise ValueError(f"Genes not in {args.expression}: {missing_genes}!!")

    def by_patient(table: pandas.DataFrame, column: str, tissue: str, samples: str = "sample") -> pandas.Series:
        """
        by_patient: value of one sample-level column for the PSM sample of each patient (missing when not profiled); samples="sample" uses WES IDs (12C1), samples="RNA sample" uses RNA IDs (12C)
        """
        return pandas.Series(data=[table.loc[sample, column] if (sample in table.index) else float("nan") for sample in data[f"{tissue} {samples}"]], index=data.index, dtype=float)

    # B1: PSM and WES-based purity (Sequenza cellularity) and ploidy
    b1 = pandas.DataFrame(data=[{"Tissue": tissue, "Variable": column} | revision00.spearman(x=data[psm], y=by_patient(table=sequenza_data, column=column, tissue=tissue)) for tissue, column in itertools.product(["Precancer", "Primary"], ["Cellularity", "Ploidy"])])

    # B2: PSM and RNA-based cell-type proportions
    b2 = pandas.DataFrame(data=[{"Tissue": tissue, "Cell type": cell} | revision00.spearman(x=data[psm], y=by_patient(table=deconvolution_data, column=cell, tissue=tissue, samples="RNA sample")) for tissue, cell in itertools.product(["Precancer", "Primary"], cell_types)])
    b2["BH-adjusted p (within tissue)"] = b2.groupby(by="Tissue")["p"].transform(func=revision00.benjamini_hochberg)

    # B3: candidate gene expression and PSM, before and after control for purity or one cell type at a time
    b3_rows = list()
    for gene, tissue in itertools.product(args.genes, ["Precancer", "Primary"]):
        expression = by_patient(table=expression_data, column=gene, tissue=tissue, samples="RNA sample")
        raw_pearson = revision00.pearson(x=data[psm], y=expression)
        raw_spearman = revision00.spearman(x=data[psm], y=expression)

        covariate_sets = [("Sequenza cellularity", by_patient(table=sequenza_data, column="Cellularity", tissue=tissue).to_frame(name="Cellularity"))]
        covariate_sets += [(f"Deconvolution: {cell}", by_patient(table=deconvolution_data, column=cell, tissue=tissue, samples="RNA sample").to_frame(name=cell)) for cell in cell_types]

        for covariate_name, covariates in covariate_sets:
            adjusted = revision00.partial_spearman(x=data[psm], y=expression, covariates=covariates)
            b3_rows.append({"Gene": gene, "Tissue": tissue, "n (expression)": raw_spearman["n"], "Pearson r": raw_pearson["r"], "Pearson p": raw_pearson["p"], "Spearman rho": raw_spearman["rho"], "Spearman p": raw_spearman["p"], "Covariate": covariate_name, "n (with covariate)": adjusted["n"], "partial rho": adjusted["rho"], "partial p": adjusted["p"]})
    b3 = pandas.DataFrame(data=b3_rows)

    for name, table in [("B1", b1), ("B2", b2), ("B3", b3)]:
        print(name)
        print(table.to_string())

    revision00.write_excel(sheets={"B1 PSM-purity": b1, "B2 PSM-cell types": b2, "B3 genes-partial": b3}, filename=args.output)

