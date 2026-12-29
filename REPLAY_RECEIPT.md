# Replay receipt

All runs were made by the producer. They concern the programs in `package/` and are not an independent reproduction. No program checks the written arguments in the paper.

| Run | System | Result |
|---|---|---|
| The output stored in `package/expected/` | macOS, arm64, CPython 3.13.5, python-flint 0.9.0 | stored output |
| `package/replay.py`, without and with `PYTHONOPTIMIZE=1`, on the files unpacked from the release ZIP | the same | made before the release was published; the result is in the release notes on GitHub |
| Digests and `package/replay.py`, without and with `PYTHONOPTIMIZE=1`, by the research CI | Linux, x86-64, CPython 3.13, python-flint 0.9.0 | on every push |
