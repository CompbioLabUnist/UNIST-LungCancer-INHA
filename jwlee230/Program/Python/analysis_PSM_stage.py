"""
analysis_PSM_stage.py: PSM, pathological stage, and censoring-aware survival comparisons (Comment #2-1; analyses D1-D3)
"""
import argparse
import itertools
import lifelines.statistics
import pandas
import scipy.stats
import revision00

survival_columns = {"RFS": "Recurrence-Free Survival", "OS": "Overall Survival"}

if __name__ == "__main__":
    parser = argparse.ArgumentParser()

    parser.add_argument("psm", help="Mutation Shared Proportion TSV file", type=str)
    parser.add_argument("output", help="Output XLSX file", type=str)
    parser.add_argument("--categorical", help="Clinical columns to cross with PSM quartiles", type=str, nargs="+", default=["Stage"])
    parser.add_argument("--stage-column", help="Stage column", type=str, default="Stage")
    parser.add_argument("--stage-one", help="Value of stage I in the stage column", type=str, default="1")
    parser.add_argument("--rfs-event", help="Events counted for RFS", choices=["recurrence", "recurrence-or-death"], default="recurrence-or-death")
    parser.add_argument("--permutations", help="Monte Carlo permutations for the exact test", type=int, default=100000)
    parser.add_argument("--bootstrap", help="Bootstrap replicates for Harrell's C", type=int, default=2000)
    parser.add_argument("--seed", help="Random seed", type=int, default=2026)
    parser.add_argument("--expected-patients", help="Stop unless this many patients have PSM (0: no check)", type=int, default=0)

    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--SQC", help="Get SQC patient only", action="store_true", default=False)
    group.add_argument("--ADC", help="Get ADC patient only", action="store_true", default=False)

    args = parser.parse_args()

    if not args.psm.endswith(".tsv"):
        raise ValueError("PSM must end with .TSV!!")
    elif not args.output.endswith(".xlsx"):
        raise ValueError("Output must end with .XLSX!!")
    elif args.permutations < 1000:
        raise ValueError("Use at least 1,000 permutations!!")

    psm = revision00.psm_column
    data = revision00.read_psm_table(filename=args.psm, histology="SQC" if args.SQC else "ADC", expected_patients=args.expected_patients)
    data["Stage (text)"] = data[args.stage_column].astype(dtype=str).str.replace(pat=".0", repl="", regex=False)

    recurrence = revision00.to_event(values=data["Recurrence"])
    death = revision00.to_event(values=data["Death"])
    events = {"RFS": recurrence if (args.rfs_event == "recurrence") else ((recurrence + death) > 0).astype(dtype=int), "OS": death}

    # D0: quartile assignment, checked against the stored "PSM class" column when present
    d0 = data.groupby(by="PSM quartile")[psm].agg(func=["count", "min", "max"]).reset_index()
    if "PSM class" in set(data.columns):
        d0 = d0.merge(right=pandas.crosstab(index=data["PSM quartile"], columns=data["PSM class"]).add_prefix(prefix="PSM class ").reset_index(), on="PSM quartile", how="left")

    # D1: PSM and stage (continuous PSM) and quartile x categorical tables (exact test instead of chi-square)
    stage_groups = [values for _, values in data.groupby(by="Stage (text)")[psm]]
    kruskal_statistic, kruskal_p = scipy.stats.kruskal(*stage_groups)  # the samples are variadic *args
    stage_numeric = pandas.to_numeric(arg=data[args.stage_column], errors="coerce")
    d1_continuous = pandas.DataFrame(data=[
        {"Test": "Kruskal-Wallis (PSM by stage)", "n": int(data["Stage (text)"].notna().sum()), "Statistic": kruskal_statistic, "p": kruskal_p},
        {"Test": "Spearman (PSM vs ordinal stage)"} | {key: value for key, value in revision00.spearman(x=data[psm], y=stage_numeric).items()},
    ])
    d1_summary = data.groupby(by="Stage (text)")[psm].describe().reset_index()
    d1_tables = pandas.DataFrame(data=[{"Variable": column} | revision00.fisher_freeman_halton(rows=data["PSM quartile"], columns=data[column], permutations=args.permutations, seed=args.seed) for column in args.categorical])

    # D2: Q1 (PSM-H) vs Q4 (PSM-L), unstratified and stratified by stage
    extreme = data.loc[data["PSM quartile"].isin(["Q1", "Q4"])]
    is_high = (extreme["PSM quartile"] == "Q1").astype(dtype=int)
    d2_rows = list()
    for endpoint, column in survival_columns.items():
        high = extreme.loc[(is_high == 1)]
        low = extreme.loc[(is_high == 0)]
        unstratified = lifelines.statistics.logrank_test(durations_A=high[column], durations_B=low[column], event_observed_A=events[endpoint].loc[high.index], event_observed_B=events[endpoint].loc[low.index])
        stratified = revision00.stratified_logrank(durations=extreme[column], events=events[endpoint].loc[extreme.index], groups=is_high, strata=extreme["Stage (text)"])
        d2_rows.append({"Endpoint": endpoint, "n Q1": high.shape[0], "events Q1": int(events[endpoint].loc[high.index].sum()), "n Q4": low.shape[0], "events Q4": int(events[endpoint].loc[low.index].sum()), "log-rank p (unstratified)": unstratified.p_value, "log-rank p (stratified by stage)": stratified["p"], "O-E Q1 (stratified)": stratified["O-E (group 1)"]})
    d2 = pandas.DataFrame(data=d2_rows)
    d2_strata = pandas.crosstab(index=[extreme["Stage (text)"], extreme["PSM quartile"]], columns=events["RFS"].loc[extreme.index].map(arg={0: "RFS censored", 1: "RFS event"})).reset_index()

    # D3: stage I alone, and censoring-aware concordance of continuous PSM (all patients and stage I)
    d3_rows = list()
    for subset, endpoint in itertools.product(["All patients", "Stage I"], survival_columns):
        column = survival_columns[endpoint]
        subset_data = data if (subset == "All patients") else data.loc[(data["Stage (text)"] == args.stage_one)]
        harrell = revision00.concordance(durations=subset_data[column], events=events[endpoint].loc[subset_data.index], risk=subset_data[psm], bootstrap=args.bootstrap, seed=args.seed)
        days = revision00.spearman(x=subset_data[psm], y=subset_data[column])

        high = subset_data.loc[(subset_data["PSM quartile"] == "Q1")]
        low = subset_data.loc[(subset_data["PSM quartile"] == "Q4")]
        if (high.shape[0] > 1) and (low.shape[0] > 1):
            quartile_p = lifelines.statistics.logrank_test(durations_A=high[column], durations_B=low[column], event_observed_A=events[endpoint].loc[high.index], event_observed_B=events[endpoint].loc[low.index]).p_value
        else:
            quartile_p = float("nan")

        d3_rows.append({"Subset": subset, "Endpoint": endpoint} | {f"Harrell {key}": value for key, value in harrell.items()} | {"n Q1": high.shape[0], "n Q4": low.shape[0], "log-rank p (Q1 vs Q4)": quartile_p, "Spearman rho (PSM vs days, ignores censoring)": days["rho"], "Spearman p": days["p"]})
    d3 = pandas.DataFrame(data=d3_rows)

    for name, table in [("D0", d0), ("D1", d1_continuous), ("D1 tables", d1_tables), ("D2", d2), ("D3", d3)]:
        print(name)
        print(table.to_string())

    revision00.write_excel(sheets={"D0 quartiles": d0, "D1 stage summary": d1_summary, "D1 continuous": d1_continuous, "D1 exact tests": d1_tables, "D2 Q1vsQ4": d2, "D2 strata": d2_strata, "D3 stage I and C": d3}, filename=args.output)
