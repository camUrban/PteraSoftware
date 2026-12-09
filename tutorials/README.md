# Tutorials

These notebooks walk through using Ptera Software step by step.

## Matching Your Installed Version

The notebooks on the `main` branch track the latest source, which can be ahead of the latest release on PyPI. If you installed Ptera Software with `pip install pterasoftware`, a notebook from `main` may use classes or parameters that your installed version doesn't have yet. Use one of these instead:

- The [tutorials page](https://docs.pterasoftware.com/en/stable/tutorials.html) of the stable documentation, which shows each notebook as of the latest release.
- The `tutorials/` directory at the tag for your installed version. Find your version with `pip show pterasoftware`, then browse `https://github.com/camUrban/PteraSoftware/tree/vX.Y.Z/tutorials`, replacing `X.Y.Z` with your version.

Releases up to and including v5.1.0 have no tutorials. If you have one of those versions, use the [examples](../examples/README.md) instead.

To run the notebooks on `main` as they are, install Ptera Software from source by following the environment setup instructions in the [Contributing Guidelines](../CONTRIBUTING.md#contributing-code).
