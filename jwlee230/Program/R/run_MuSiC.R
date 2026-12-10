rm(list=ls())

library(package=optparse)
option_list = list(make_option(opt_str=c("-i", "--input"), type="character", default=NULL, help="Input TSV file"),
                   make_option(opt_str=c("-a", "--annotation"), type="character", default=NULL, help="Reference annotation TXT file"),
                   make_option(opt_str=c("-r", "--reference"), type="character", default=NULL, help="Reference RDS file"),
                   make_option(opt_str=c("-o", "--output"), type="character", default=NULL, help="Output TSV file"))
opt_parser = OptionParser(option_list=option_list)
opt = parse_args(object=opt_parser)

main <- function(input_file, annotation_file, reference_file, output_file)
{
    library(package=Biobase)
    library(package=MuSiC)
    require(package=data.table)

    input_data <- read.table(file=input_file, sep="\t", header=TRUE, row.names=1, check.names=FALSE)
    input_eset <- new(Class="ExpressionSet", exprs=as.matrix(x=input_data))

    annotation_data <- na.omit(object=read.table(file=annotation_file, sep="\t", header=TRUE, row.names=1))
    annotation_data <- annotation_data[annotation_data$Sample_Origin %in% c("nLung", "tLung"), ]
    cells <- sort(x=rownames(x=annotation_data))
    annotation_data <- annotation_data[cells, ]
    print(x=head(x=annotation_data))

    reference_data <- readRDS(file=reference_file)
    reference_data <- as.data.frame(x=reference_data[, cells])
    stopifnot(identical(x=colnames(x=reference_data), y=rownames(x=annotation_data)))

    reference_eset <- ExpressionSet(assayData=as.matrix(x=reference_data), phenoData=AnnotatedDataFrame(data=data.frame(row.names=colnames(x=reference_data), samples=annotation_data[["Sample"]], clusters=annotation_data[["Cell_subtype"]])))
    print(x=reference_eset)

    estimation_proportion <- music_prop(bulk.eset=input_eset, sc.eset=reference_eset, clusters="clusters", samples="samples", verbose=TRUE)

    print(x=head(x=estimation_proportion$Est.prop.weighted))
    write.table(x=estimation_proportion$Est.prop.weighted, file=output_file, quote=FALSE, sep="\t", col.names=NA)
}

if (length(x=opt) == 5)
{
    main(input_file=opt$input, annotation_file=opt$annotation, reference_file=opt$reference, output_file=opt$output)
} else {
    print_help(object=opt_parser)
}
