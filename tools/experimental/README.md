# Experimental protocols and original command paths

The [source tool guide](../README.md) covers the supported commands,
dependencies, packed input checks and examples. Run them from the
checkout with `python3 -B -m tools.NAME`. Replace `NAME` with the
command name, for example `prescreen_global`.

Existing scripts can still use the Python files here. The original
`stage2_validate.py` command and its Python `main()` warn when a compact embedding forces the
historic raw mismatch calculation. The module command requires an
explicit `--peer-ratios raw` for that calculation. Both record which
ratio was used.

Studies that verify exact file hashes must keep their pinned checkout.
These forwarding files have different bytes from the old implementations.

[Backward snowballing](BACKWARD_SNOWBALL.md) is an experimental extension
of the [profile scanner](../PROFILE_SCAN.md). The [counting benchmark](prescreen_benchmark/README.md)
and the regression tests for the original paths remain here.
