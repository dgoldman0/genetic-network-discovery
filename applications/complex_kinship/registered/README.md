# Verifying the registered simulations

The four-person and fifth-relative studies record hashes of their own
verification scripts, the Kinship command and, in the second study, the
package metadata. The 0.7.0 toolkit changed the command and metadata.
Kinship 0.2.1 also changed the Python interface and network adapter.
Kinship 0.2.2 allows two-person marker arrays for local copy comparisons.
The original inputs remain available here for an offline replay.

| Registered input | File here |
|---|---|
| Four-person `verify.py` | [four.py](four.py) |
| Fifth-relative `verify.py` | [five.py](five.py) |
| Kinship `__main__.py` | [kinship_cli.py](kinship_cli.py) |
| Kinship `__init__.py` | [kinship_init.py](kinship_init.py) |
| Kinship `network.py` | [kinship_network.py](kinship_network.py) |
| Kinship `markers.py` | [kinship_markers.py](kinship_markers.py) |
| Kinship `pyproject.toml` | [kinship.toml](kinship.toml) |

These files match revision `cbf3c53ef5d2d75bc9f9ebb3f617ee4976099569`.
The [four-person](../outputs/inputs.tsv) and [fifth-relative](../fifth_relative/outputs/inputs.tsv)
manifests identify every required input. [Staging](replay.py) takes the
other files from this tree, verifies every size and digest, and places
each file at its registered path in a separate directory. The original
verifiers then check the stored tables and their checksums.

Run either study's `verify.py` for its archived results. With
`--outputs` pointing to a fresh run, verification uses the live source
inventory that the simulation recorded. A fresh run can reproduce the
scientific tables while its input inventory differs. For a byte comparison
with the archive, use the recorded numerical environment and stage the
original tree from the repository root before following the simulation
steps there.

```sh
trial=$(mktemp -d)
python3 -B -S applications/complex_kinship/registered/replay.py "$trial/original"
cd "$trial/original/applications/complex_kinship"
python3 -B -S verify.py
python3 -B -S fifth_relative/verify.py
```
