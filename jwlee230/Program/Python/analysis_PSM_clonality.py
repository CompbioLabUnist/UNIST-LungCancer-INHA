"""
analysis_PSM_clonality.py: clonal relatedness, cancer cell fraction of shared mutations, and shared drivers (Comment #1-10; analyses C1-C3)
"""
import argparse
import multiprocessing
import typing
import numpy
import pandas
import scipy.stats
import tqdm
import revision00
import step00

maf_columns = ["Hugo_Symbol", "Variant_Type", "t_depth", "t_alt_count"] + step00.sharing_strategy + [step00.nonsynonymous_column]
autosomes = {f"chr{number}" for number in range(1, 23)}


def read_maf(filename: str) -> pandas.DataFrame:
    data = pandas.read_csv(filepath_or_buffer=filename, sep="\t", comment="#", usecols=maf_columns, low_memory=False)
    data["Sample"] = step00.get_id(ID=filename)
    data["Key"] = list(data[step00.sharing_strategy].astype(dtype=str).itertuples(index=False, name=None))
    return data


def read_segments(filename: str) -> pandas.DataFrame:
    data = pandas.read_csv(filepath_or_buffer=filename, sep="\t", usecols=["chromosome", "start.pos", "end.pos", "CNt"]).dropna(axis="index")
    data["Sample"] = filename.split(sep="/")[-2]
    return data


def add_ccf(mutations: pandas.DataFrame, segments: pandas.DataFrame, purity: float) -> pandas.DataFrame:
    """
    add_ccf: cancer cell fraction assuming multiplicity 1; a mutation is called clonal when the upper 95% bound of its CCF reaches 1
    """
    mutations = mutations.copy()
    copy_number = numpy.full(shape=mutations.shape[0], fill_value=numpy.nan)

    for chromosome, chromosome_segments in segments.groupby(by="chromosome"):
        chromosome_segments = chromosome_segments.sort_values(by="start.pos")
        starts = chromosome_segments["start.pos"].to_numpy()
        ends = chromosome_segments["end.pos"].to_numpy()
        copies = chromosome_segments["CNt"].to_numpy()

        selected = numpy.flatnonzero(a=(mutations["Chromosome"] == chromosome).to_numpy())
        positions = mutations["Start_Position"].to_numpy()[selected]
        index = numpy.searchsorted(a=starts, v=positions, side="right") - 1
        inside = (index >= 0) & (positions <= ends[numpy.clip(a=index, a_min=0, a_max=None)])
        copy_number[selected[inside]] = copies[index[inside]]

    depth = mutations["t_depth"].to_numpy(dtype=float)
    alt = mutations["t_alt_count"].to_numpy(dtype=float)
    scale = (purity * copy_number + 2 * (1 - purity)) / purity

    # Clopper-Pearson upper bound of the VAF; numpy.where, numpy.maximum, numpy.minimum and numpy.isnan take their arrays as positional-only arguments.
    vaf_upper = numpy.where(alt >= depth, 1.0, scipy.stats.beta.ppf(q=0.975, a=alt + 1, b=numpy.maximum(depth - alt, 1)))
    ccf_upper = vaf_upper * scale

    mutations["Copy number"] = copy_number
    mutations["CCF"] = numpy.minimum(alt / depth * scale, 1.0)
    mutations["CCF upper"] = ccf_upper
    mutations["Clonal"] = numpy.where(numpy.isnan(ccf_upper), numpy.nan, (ccf_upper >= 1.0).astype(float))
    mutations.loc[~(mutations["Chromosome"].isin(autosomes)), ["CCF", "CCF upper", "Clonal"]] = numpy.nan
    return mutations


def fraction(numerator: int, denominator: int) -> float:
    return numerator / denominator if denominator else numpy.nan


if __name__ == "__main__":
    parser = argparse.ArgumentParser()

    parser.add_argument("psm", help="Mutation Shared Proportion TSV file", type=str)
    parser.add_argument("sequenza", help="Sequenza sample TSV file (Cellularity)", type=str)
    parser.add_argument("cgc", help="Cancer Gene Census CSV file", type=str)
    parser.add_argument("output", help="Output XLSX file", type=str)
    parser.add_argument("--maf", help="Mutect2 PASS MAF files", type=str, nargs="+", required=True)
    parser.add_argument("--segments", help="Sequenza segments.txt files", type=str, nargs="+", required=True)
    parser.add_argument("--hotspot-patients", help="Exclude positions mutated in at least this many patients from the relatedness test", type=int, default=2)
    parser.add_argument("--expected-patients", help="Stop unless this many patients have PSM (0: no check)", type=int, default=0)
    parser.add_argument("--cpus", help="CPUs to use", type=int, default=1)

    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--SQC", help="Get SQC patient only", action="store_true", default=False)
    group.add_argument("--ADC", help="Get ADC patient only", action="store_true", default=False)

    args = parser.parse_args()

    if list(filter(lambda x: not x.endswith(".maf"), args.maf)):
        raise ValueError("MAF must end with .MAF!!")
    elif list(filter(lambda x: not x.endswith("_segments.txt"), args.segments)):
        raise ValueError("Segments must end with _segments.txt!!")
    elif not args.output.endswith(".xlsx"):
        raise ValueError("Output must end with .XLSX!!")
    elif args.cpus < 1:
        raise ValueError("CPUs must be positive!!")

    psm = revision00.psm_column
    data = revision00.read_psm_table(filename=args.psm, histology="SQC" if args.SQC else "ADC", expected_patients=args.expected_patients)
    wanted_samples = set(data["Precancer sample"]) | set(data["Primary sample"])

    sequenza_data = pandas.read_csv(filepath_or_buffer=args.sequenza, sep="\t", index_col=0)
    driver_genes = set(pandas.read_csv(filepath_or_buffer=args.cgc)["Gene Symbol"])

    maf_files = [filename for filename in args.maf if step00.get_id(ID=filename) in wanted_samples]
    segment_files = [filename for filename in args.segments if filename.split(sep="/")[-2] in wanted_samples]
    with multiprocessing.Pool(processes=args.cpus) as pool:
        mutation_data = pandas.concat(objs=pool.map(func=read_maf, iterable=maf_files), ignore_index=True)
        segment_data = pandas.concat(objs=pool.map(func=read_segments, iterable=segment_files), ignore_index=True)
    mutation_data["Patient"] = [step00.get_patient(ID=sample) for sample in mutation_data["Sample"]]
    mutation_data["Nonsynonymous"] = mutation_data[step00.nonsynonymous_column].isin(step00.nonsynonymous_mutations)

    # Cohort hotspots: identical mutations seen in several patients are not evidence of shared ancestry
    patients_per_key = mutation_data.groupby(by="Key")["Patient"].nunique()
    hotspot_keys = set(patients_per_key.loc[(patients_per_key >= args.hotspot_patients)].index)
    territory = 3 * step00.WES_length

    patient_rows = list()
    driver_rows = list()
    for patient in tqdm.tqdm(iterable=list(data.index)):
        precancer_sample = data.loc[patient, "Precancer sample"]
        primary_sample = data.loc[patient, "Primary sample"]
        precancer = mutation_data.loc[(mutation_data["Sample"] == precancer_sample)]
        primary = mutation_data.loc[(mutation_data["Sample"] == primary_sample)]

        row: typing.Dict[str, typing.Any] = {"Patient": patient, "Precancer": precancer_sample, "Primary": primary_sample, "PSM (table)": data.loc[patient, psm]}
        if precancer.empty or primary.empty:
            row["Note"] = "MAF missing"
            patient_rows.append(row)
            continue

        shared_keys = set(precancer["Key"]) & set(primary["Key"])
        shared_nonsynonymous = set(precancer.loc[precancer["Nonsynonymous"], "Key"]) & set(primary.loc[primary["Nonsynonymous"], "Key"])
        row["Primary mutations"] = primary["Key"].nunique()
        row["Precancer mutations"] = precancer["Key"].nunique()
        row["Shared mutations"] = len(shared_keys)
        row["PSM (all mutations)"] = fraction(numerator=len(shared_keys), denominator=row["Primary mutations"])
        row["PSM (nonsynonymous, recomputed)"] = fraction(numerator=len(shared_nonsynonymous), denominator=primary.loc[primary["Nonsynonymous"], "Key"].nunique())

        # C1: relatedness. Under independence, a shared SNV needs both lesions to hit the same base and allele by chance.
        primary_snv = set(primary.loc[(primary["Variant_Type"] == "SNP"), "Key"]) - hotspot_keys
        precancer_snv = set(precancer.loc[(precancer["Variant_Type"] == "SNP"), "Key"]) - hotspot_keys
        shared_snv = len(primary_snv & precancer_snv)
        row["Shared SNVs (hotspots excluded)"] = shared_snv
        row["Expected shared SNVs if independent"] = len(primary_snv) * len(precancer_snv) / territory
        row["Relatedness p (hypergeometric)"] = scipy.stats.hypergeom.sf(k=shared_snv - 1, M=territory, n=len(primary_snv), N=len(precancer_snv))

        # C2: cancer cell fraction of shared and private mutations
        for name, sample, mutations in [("Primary", primary_sample, primary), ("Precancer", precancer_sample, precancer)]:
            purity = sequenza_data.loc[sample, "Cellularity"] if (sample in sequenza_data.index) else numpy.nan
            row[f"{name} purity"] = purity
            if numpy.isnan(purity):
                continue
            ccf_data = add_ccf(mutations=mutations, segments=segment_data.loc[(segment_data["Sample"] == sample)], purity=purity)
            ccf_data = ccf_data.loc[ccf_data["Clonal"].notna()]
            shared = ccf_data.loc[ccf_data["Key"].isin(shared_keys)]
            private = ccf_data.loc[~(ccf_data["Key"].isin(shared_keys))]
            row[f"{name}: shared with CCF"] = shared.shape[0]
            row[f"{name}: clonal fraction of shared"] = shared["Clonal"].mean()
            row[f"{name}: clonal fraction of private"] = private["Clonal"].mean()
            row[f"{name}: median CCF of shared"] = shared["CCF"].median()
            row[f"{name}: median CCF of private"] = private["CCF"].median()
            if name == "Primary":
                clonal_keys = set(ccf_data.loc[(ccf_data["Clonal"] == 1), "Key"])
                row["Primary clonal mutations"] = len(clonal_keys)
                row["Shared fraction of primary clonal mutations"] = fraction(numerator=len(clonal_keys & shared_keys), denominator=len(clonal_keys))

        # C3: shared driver mutations
        primary_drivers = set(primary.loc[primary["Nonsynonymous"] & primary["Hugo_Symbol"].isin(driver_genes), "Hugo_Symbol"])
        shared_drivers = set(primary.loc[primary["Nonsynonymous"] & primary["Hugo_Symbol"].isin(driver_genes) & primary["Key"].isin(shared_keys), "Hugo_Symbol"])
        row["Shared driver genes"] = ",".join(sorted(shared_drivers))
        driver_rows += [{"Patient": patient, "Gene": gene, "Shared": gene in shared_drivers} for gene in primary_drivers]
        patient_rows.append(row)

    c_patients = pandas.DataFrame(data=patient_rows)
    c_patients["Relatedness BH-adjusted p"] = revision00.benjamini_hochberg(p_values=c_patients["Relatedness p (hypergeometric)"])
    c_patients["PSM difference (table - recomputed)"] = c_patients["PSM (table)"] - c_patients["PSM (nonsynonymous, recomputed)"]

    driver_data = pandas.DataFrame(data=driver_rows, columns=["Patient", "Gene", "Shared"])
    c_drivers = driver_data.groupby(by="Gene").agg(**{"Patients with primary driver mutation": ("Patient", "nunique"), "Patients with shared driver mutation": ("Shared", "sum")}).reset_index().sort_values(by=["Patients with shared driver mutation", "Patients with primary driver mutation"], ascending=False)

    c_summary = pandas.DataFrame(dtype=object, data=[
        {"Item": "Patients analyzed", "Value": int(c_patients["Shared mutations"].notna().sum())},
        {"Item": "Hotspot keys excluded", "Value": len(hotspot_keys)},
        {"Item": "Related (BH-adjusted p < 0.01)", "Value": int((c_patients["Relatedness BH-adjusted p"] < 0.01).sum())},
        {"Item": "Patients with any shared driver", "Value": int((c_patients["Shared driver genes"].fillna(value="") != "").sum())},
        {"Item": "Max |PSM table - recomputed|", "Value": c_patients["PSM difference (table - recomputed)"].abs().max()},
        {"Item": "Max PSM (table)", "Value": c_patients["PSM (table)"].max()},
    ])

    print(c_summary.to_string())
    print(c_drivers.head(n=20).to_string())

    revision00.write_excel(sheets={"C summary": c_summary, "C1-C2 patients": c_patients, "C3 drivers": c_drivers}, filename=args.output)
