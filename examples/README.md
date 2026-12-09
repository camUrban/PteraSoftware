# Examples

These scripts demonstrate the full range of Ptera Software's features and solvers.

## Matching Your Installed Version

The scripts on the `main` branch track the latest source, which can be ahead of the latest release on PyPI. If you installed Ptera Software with `pip install pterasoftware`, a script from `main` may use classes or parameters that your installed version doesn't have yet. Use one of these instead:

- The [examples page](https://docs.pterasoftware.com/en/stable/examples.html) of the stable documentation, which shows each script as of the latest release.
- The `examples/` directory at the tag for your installed version. Find your version with `pip show pterasoftware`, then browse `https://github.com/camUrban/PteraSoftware/tree/vX.Y.Z/examples`, replacing `X.Y.Z` with your version.

To run the scripts on `main` as they are, install Ptera Software from source by following the environment setup instructions in the [Contributing Guidelines](../CONTRIBUTING.md#contributing-code).
