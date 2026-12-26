# The C++ interface of dqrng attaches dqrng when the first random numbers are
# drawn. Attaching it here keeps the warning that dqrng was built under a later
# version of R out of the results of the tests.
suppressWarnings(library(dqrng))
