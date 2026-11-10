# Send the graphics the tests draw to a null device, so that no Rplots.pdf
# is written into tests/testthat (and committed by mistake).
grDevices::pdf(NULL)
