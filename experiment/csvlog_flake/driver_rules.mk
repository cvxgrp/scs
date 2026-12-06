# csvlog flake experiment (scratch branch, never merged; see README.md).
# run_arm.sh appends this to the Makefile of a scratch copy of the tree: the
# driver is built with the same CFLAGS, LDFLAGS and BLAS flags as the
# Makefile's run_tests_* targets.
$(OUT)/csvx_driver_indirect: experiment/csvlog_flake/csvx_driver.c $(OUT)/libscsindir.a
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS) $(BLASLDFLAGS) -Itest
$(OUT)/csvx_driver_direct: experiment/csvlog_flake/csvx_driver.c $(OUT)/libscsdir.a
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS) $(BLASLDFLAGS) -Itest
