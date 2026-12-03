Rcpp::compileAttributes("..", verbose = TRUE)
f <- "RcppExports.cpp"
x <- readLines(f)
x <- x[!grepl("RcppEigen", x, fixed = TRUE)]
i <- grep("#include <Rcpp.h>", x, fixed = TRUE)
x <- append(x, "#include <RTMB.h>", after = i)
i <- grep("RcppExport void R_init", x, fixed = TRUE)
x <- append(x, "void rtmb_set_shared_pointers();", after = i - 1)
i <- grep("R_useDynamicSymbols", x, fixed = TRUE)
x <- append(x, "    rtmb_set_shared_pointers();", after = i)
writeLines(x, f)
