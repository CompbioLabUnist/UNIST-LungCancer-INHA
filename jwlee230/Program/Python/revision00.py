"""
revision00.py: shared helpers for the Lung Cancer revision analyses (Comments #1-5, #1-7, #1-10, #2-1, #2-3)
"""
import re
import typing
import lifelines.utils
import numpy
import pandas
import scipy.special
import scipy.stats
import statsmodels.stats.multitest
import step00

psm_column = step00.sharing_columns[0]
event_codes = {"1": 1, "1.0": 1, "YES": 1, "TRUE": 1, "0": 0, "0.0": 0, "NO": 0, "FALSE": 0}
quartile_labels = ["Q1", "Q2", "Q3", "Q4"]


def read_psm_table(filename: str, histology: str, expected_patients: int) -> pandas.DataFrame:
    """
    read_psm_table: read the Mutation Shared Proportion table, keep one histology, and check the patient count
    """
    data = pandas.read_csv(filepath_or_buffer=filename, sep="\t", index_col=0)
    data.index = data.index.astype(dtype=str)
    data = data.loc[(data["Histology"] == histology) & (data[psm_column].notna())].copy()

    if (expected_patients > 0) and (data.shape[0] != expected_patients):
        raise ValueError(f"{histology}: {data.shape[0]} patients have PSM, but {expected_patients} were expected!!")

    data["Precancer sample"] = data[f"{psm_column}-sample"].astype(dtype=str)
    data["Primary sample"] = [step00.get_paired_primary(ID=sample) for sample in data["Precancer sample"]]
    data["Precancer RNA sample"] = [re.sub(pattern=r"\d+$", repl="", string=sample) for sample in data["Precancer sample"]]
    data["Primary RNA sample"] = [re.sub(pattern=r"\d+$", repl="", string=sample) for sample in data["Primary sample"]]
    data["PSM quartile"] = quartile_groups(values=data[psm_column])
    return data


def to_event(values: pandas.Series) -> pandas.Series:
    """
    to_event: convert 0/1 or NO/YES codes to 0/1 integers and stop on any other code
    """
    codes = values.astype(dtype=str).str.strip().str.upper()
    unknown_codes = sorted(set(codes) - set(event_codes))
    if unknown_codes:
        raise ValueError(f"Unknown event codes in {values.name}: {unknown_codes}")
    return codes.map(arg=event_codes)


def quartile_groups(values: pandas.Series) -> pandas.Series:
    """
    quartile_groups: Q1 is the highest and Q4 the lowest quartile; ties at a boundary are broken by table order
    """
    ranks = values.rank(method="first", ascending=False)
    return pandas.qcut(x=ranks, q=4, labels=quartile_labels).astype(dtype=str)


def spearman(x: pandas.Series, y: pandas.Series) -> typing.Dict[str, float]:
    """
    spearman: Spearman correlation on the patients or samples present in both series
    """
    data = pandas.concat(objs=[x.to_frame(name="x"), y.to_frame(name="y")], axis="columns", join="inner").dropna(axis="index")
    if (data.shape[0] < 4) or (data["x"].nunique() < 2) or (data["y"].nunique() < 2):
        return {"n": data.shape[0], "rho": numpy.nan, "p": numpy.nan}
    rho, p = scipy.stats.spearmanr(a=data["x"], b=data["y"])
    return {"n": data.shape[0], "rho": rho, "p": p}


def pearson(x: pandas.Series, y: pandas.Series) -> typing.Dict[str, float]:
    """
    pearson: Pearson correlation on the patients or samples present in both series
    """
    data = pandas.concat(objs=[x.to_frame(name="x"), y.to_frame(name="y")], axis="columns", join="inner").dropna(axis="index")
    if (data.shape[0] < 4) or (data["x"].nunique() < 2) or (data["y"].nunique() < 2):
        return {"n": data.shape[0], "r": numpy.nan, "p": numpy.nan}
    r, p = scipy.stats.pearsonr(x=data["x"], y=data["y"])
    return {"n": data.shape[0], "r": r, "p": p}


def partial_spearman(x: pandas.Series, y: pandas.Series, covariates: pandas.DataFrame) -> typing.Dict[str, float]:
    """
    partial_spearman: correlation between the residuals of rank(x) and rank(y) after linear regression on the ranks of the covariates
    """
    data = pandas.concat(objs=[x.to_frame(name="x"), y.to_frame(name="y"), covariates], axis="columns", join="inner").dropna(axis="index")
    covariate_count = covariates.shape[1]
    degrees_of_freedom = data.shape[0] - covariate_count - 2

    if (degrees_of_freedom < 2) or (data.nunique().min() < 2):
        return {"n": data.shape[0], "rho": numpy.nan, "p": numpy.nan}

    ranks = data.rank(axis="index")
    design = numpy.column_stack(tup=[numpy.ones(shape=data.shape[0]), ranks.iloc[:, 2:].to_numpy()])

    residuals = dict()
    for column in ["x", "y"]:
        coefficients = numpy.linalg.lstsq(a=design, b=ranks[column].to_numpy(), rcond=None)[0]
        residuals[column] = ranks[column].to_numpy() - design @ coefficients

    rho = numpy.corrcoef(x=residuals["x"], y=residuals["y"])[0, 1]
    if numpy.isclose(a=abs(rho), b=1.0):
        return {"n": data.shape[0], "rho": rho, "p": 0.0}

    t_statistic = rho * numpy.sqrt(degrees_of_freedom / (1 - rho ** 2))
    p = 2 * scipy.stats.t.sf(x=abs(t_statistic), df=degrees_of_freedom)
    return {"n": data.shape[0], "rho": rho, "p": p}


def benjamini_hochberg(p_values: pandas.Series) -> pandas.Series:
    """
    benjamini_hochberg: BH-adjusted p-values; missing p-values stay missing
    """
    adjusted = pandas.Series(data=numpy.nan, index=p_values.index, dtype=float)
    valid = p_values.notna()
    if valid.any():
        adjusted.loc[valid] = statsmodels.stats.multitest.multipletests(pvals=p_values.loc[valid], method="fdr_bh")[1]
    return adjusted


def fisher_freeman_halton(rows: pandas.Series, columns: pandas.Series, permutations: int, seed: int) -> typing.Dict[str, float]:
    """
    fisher_freeman_halton: Monte Carlo exact test of an r x c table with fixed margins (the approach of R fisher.test(simulate.p.value=TRUE))
    """
    data = pandas.concat(objs=[rows.to_frame(name="row"), columns.to_frame(name="column")], axis="columns", join="inner").dropna(axis="index")
    row_codes, row_levels = pandas.factorize(values=data["row"].astype(dtype=str), sort=True)
    column_codes, column_levels = pandas.factorize(values=data["column"].astype(dtype=str), sort=True)
    shape = (len(row_levels), len(column_levels))

    def statistic(codes: numpy.ndarray) -> float:
        # With fixed margins, a less probable table has a larger sum of log(n_ij!).
        # numpy.bincount and the scipy.special.gammaln ufunc take their array argument as positional-only.
        table = numpy.bincount(row_codes * shape[1] + codes, minlength=shape[0] * shape[1])
        return float(numpy.sum(a=scipy.special.gammaln(table + 1)))

    observed = statistic(codes=column_codes)
    generator = numpy.random.default_rng(seed=seed)
    exceed = sum(statistic(codes=generator.permutation(x=column_codes)) >= observed - 1e-7 for _ in range(permutations))

    table = pandas.crosstab(index=data["row"], columns=data["column"])
    chi2, chi2_p, _, expected = scipy.stats.chi2_contingency(observed=table.to_numpy(), correction=False)
    return {"n": data.shape[0], "Fisher-Freeman-Halton p (Monte Carlo)": (exceed + 1) / (permutations + 1), "permutations": permutations, "chi2 p (for comparison)": chi2_p, "minimum expected count": expected.min(), "cells with expected < 5": int((expected < 5).sum())}


def stratified_logrank(durations: pandas.Series, events: pandas.Series, groups: pandas.Series, strata: pandas.Series) -> typing.Dict[str, float]:
    """
    stratified_logrank: log-rank test of two groups with (O - E) and variance summed over strata; groups must be 0/1
    """
    data = pandas.concat(objs=[durations.to_frame(name="time"), events.to_frame(name="event"), groups.to_frame(name="group"), strata.to_frame(name="stratum")], axis="columns", join="inner").dropna(axis="index")
    observed_minus_expected = 0.0
    variance = 0.0

    for _, stratum_data in data.groupby(by="stratum"):
        for time in sorted(set(stratum_data.loc[(stratum_data["event"] == 1), "time"])):
            at_risk = stratum_data.loc[(stratum_data["time"] >= time)]
            n_total = at_risk.shape[0]
            n_group = int((at_risk["group"] == 1).sum())
            failed = at_risk.loc[(at_risk["time"] == time) & (at_risk["event"] == 1)]
            d_total = failed.shape[0]
            d_group = int((failed["group"] == 1).sum())

            observed_minus_expected += d_group - d_total * n_group / n_total
            if n_total > 1:
                variance += d_total * (n_group / n_total) * (1 - n_group / n_total) * (n_total - d_total) / (n_total - 1)

    if variance <= 0:
        return {"n": data.shape[0], "events": int(data["event"].sum()), "O-E (group 1)": observed_minus_expected, "chi2": numpy.nan, "p": numpy.nan}

    chi2 = observed_minus_expected ** 2 / variance
    return {"n": data.shape[0], "events": int(data["event"].sum()), "O-E (group 1)": observed_minus_expected, "chi2": chi2, "p": scipy.stats.chi2.sf(x=chi2, df=1)}


def concordance(durations: pandas.Series, events: pandas.Series, risk: pandas.Series, bootstrap: int, seed: int) -> typing.Dict[str, float]:
    """
    concordance: Harrell's C with a percentile bootstrap interval; C > 0.5 means a higher risk score goes with an earlier event
    """
    data = pandas.concat(objs=[durations.to_frame(name="time"), events.to_frame(name="event"), risk.to_frame(name="risk")], axis="columns", join="inner").dropna(axis="index")
    if data["event"].sum() < 1:
        return {"n": data.shape[0], "events": 0, "C": numpy.nan, "C 95% CI low": numpy.nan, "C 95% CI high": numpy.nan}

    def harrell(sample: pandas.DataFrame) -> float:
        return lifelines.utils.concordance_index(event_times=sample["time"], predicted_scores=-1 * sample["risk"], event_observed=sample["event"])

    generator = numpy.random.default_rng(seed=seed)
    replicates = list()
    for _ in range(bootstrap):
        sample = data.iloc[generator.integers(low=0, high=data.shape[0], size=data.shape[0])]
        if sample["event"].sum() > 0:
            replicates.append(harrell(sample=sample))

    low, high = numpy.percentile(a=replicates, q=[2.5, 97.5]) if replicates else (numpy.nan, numpy.nan)
    return {"n": data.shape[0], "events": int(data["event"].sum()), "C": harrell(sample=data), "C 95% CI low": low, "C 95% CI high": high}


def write_excel(sheets: typing.Dict[str, pandas.DataFrame], filename: str) -> None:
    """
    write_excel: one sheet per analysis
    """
    with pandas.ExcelWriter(path=filename, engine="openpyxl") as writer:
        for name, data in sheets.items():
            data.to_excel(excel_writer=writer, sheet_name=name, index=False)
