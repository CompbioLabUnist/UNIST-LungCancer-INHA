"""
analysis_PSM_smoking.py: PSM and smoking exposure (Comment #1-5; analyses A1-A3)
"""
import argparse
import itertools
import pandas
import scipy.stats
import revision00
import step00

if __name__ == "__main__":
    parser = argparse.ArgumentParser()

    parser.add_argument("psm", help="Mutation Shared Proportion TSV file", type=str)
    parser.add_argument("signature", help="SigProfiler COSMIC_SBS96_Activities_refit.txt file", type=str)
    parser.add_argument("output", help="Output XLSX file", type=str)
    parser.add_argument("--signature-name", help="Smoking-related signature", type=str, default="SBS4")
    parser.add_argument("--expected-patients", help="Stop unless this many patients have PSM (0: no check)", type=int, default=0)

    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--SQC", help="Get SQC patient only", action="store_true", default=False)
    group.add_argument("--ADC", help="Get ADC patient only", action="store_true", default=False)

    args = parser.parse_args()

    if not args.psm.endswith(".tsv"):
        raise ValueError("PSM must end with .TSV!!")
    elif not args.signature.endswith(".txt"):
        raise ValueError("Signature must end with .TXT!!")
    elif not args.output.endswith(".xlsx"):
        raise ValueError("Output must end with .XLSX!!")

    psm = revision00.psm_column
    data = revision00.read_psm_table(filename=args.psm, histology="SQC" if args.SQC else "ADC", expected_patients=args.expected_patients)
    data["Pack-Year"] = pandas.to_numeric(arg=data["Pack-Year"], errors="coerce")
    print(data[[psm, "Pack-Year", "Smoking", "Smoking-Detail"]])

    # A1: PSM and cumulative exposure
    a1_rows = list()
    for subset, patients in [("All patients", data.index), ("Ever-smokers", data.loc[(data["Smoking"] == "Ever")].index)]:
        a1_rows.append({"Subset": subset, "Comparison": f"{psm} vs Pack-Year"} | revision00.spearman(x=data.loc[patients, psm], y=data.loc[patients, "Pack-Year"]))
    a1 = pandas.DataFrame(data=a1_rows)

    # A2: PSM by smoking status
    a2_summary = data.groupby(by="Smoking-Detail")[psm].describe().reset_index()
    a2_rows = list()
    for first, second in itertools.combinations(["Current", "Ex", "Never"], r=2):
        first_values = data.loc[(data["Smoking-Detail"] == first), psm]
        second_values = data.loc[(data["Smoking-Detail"] == second), psm]
        if (len(first_values) < 1) or (len(second_values) < 1):
            continue
        statistic, p = scipy.stats.mannwhitneyu(x=first_values, y=second_values, alternative="two-sided")
        a2_rows.append({"Group 1": first, "n 1": len(first_values), "Group 2": second, "n 2": len(second_values), "Mann-Whitney U": statistic, "p": p})
    a2_test = pandas.DataFrame(data=a2_rows)

    # A3: PSM and the smoking signature, with and without control for pack-years
    signature_data = pandas.read_csv(filepath_or_buffer=args.signature, sep="\t", index_col=0)
    signature_data.index = [step00.get_id(ID=sample) for sample in signature_data.index]
    if args.signature_name not in set(signature_data.columns):
        raise ValueError(f"{args.signature_name} is not in {args.signature}!!")
    relative_data = signature_data.div(other=signature_data.sum(axis="columns"), axis="index")

    a3_rows = list()
    for tissue, scale in itertools.product(["Precancer", "Primary"], ["absolute", "relative"]):
        samples = data[f"{tissue} sample"]
        table = signature_data if (scale == "absolute") else relative_data
        values = pandas.Series(data=[table.loc[sample, args.signature_name] if (sample in table.index) else float("nan") for sample in samples], index=data.index, dtype=float)

        raw = revision00.spearman(x=data[psm], y=values)
        adjusted = revision00.partial_spearman(x=data[psm], y=values, covariates=data[["Pack-Year"]])
        a3_rows.append({"Tissue": tissue, "Signature": args.signature_name, "Scale": scale, "n": raw["n"], "rho": raw["rho"], "p": raw["p"], "n (Pack-Year known)": adjusted["n"], "partial rho | Pack-Year": adjusted["rho"], "partial p | Pack-Year": adjusted["p"]})
    a3 = pandas.DataFrame(data=a3_rows)

    for name, table in [("A1", a1), ("A2", a2_test), ("A3", a3)]:
        print(name)
        print(table.to_string())

    revision00.write_excel(sheets={"A1 PSM-PackYear": a1, "A2 summary": a2_summary, "A2 tests": a2_test, "A3 PSM-signature": a3}, filename=args.output)
