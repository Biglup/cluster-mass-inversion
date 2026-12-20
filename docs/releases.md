# Binding packages and releases

The [workflow](../.github/workflows/release.yml) follows the build, install and publish sequence of [twdiw-verify](https://github.com/Biglup/twdiw-verify/blob/3f2ef9b1690f01a9e97748c615781c4d72721b09/.github/workflows/release.yml). Package publication is disabled by default.

## Inspect a preview

A pull request, a push to main or a manual run builds both distributions. Open the [workflow runs](https://github.com/Biglup/cluster-mass-inversion/actions/workflows/release.yml), choose the relevant commit and download checked-packages. Artifacts are temporary and may require a signed-in GitHub account. Extract the archive before running `sha256sum -c SHA256SUMS`.

- The Python source distribution contains the native implementation and headers. CI builds a wheel from that archive, installs it and compares JSON and FITS fits. The packaging job uses [auditwheel](https://pypi.org/project/auditwheel/) to produce a manylinux wheel and reruns the tests against that wheel. The filename gives the supported Python and platform tags. Other platforms have no prebuilt wheel in this workflow.
- The npm tarball embeds the compiled WASM, ESM entry point and TypeScript declarations. CI installs it outside the package tree, type-checks a consumer and exercises both synthetic profiles.
- [Version checks](../scripts/check-version.py) inspect the archives and compare Python and npm preview versions with VERSION. The unit tests and two-bin examples run before artifact upload.

## Before a first release

1. Confirm package ownership and names, release licenses, platform coverage and acceptable scientific claims. Configure a protected GitHub environment named `release` with required reviewers.
2. Configure [PyPI trusted publishing](https://docs.pypi.org/trusted-publishers/adding-a-publisher/) and [npm trusted publishing](https://docs.npmjs.com/trusted-publishers/) for Biglup/cluster-mass-inversion, workflow `release.yml`, environment `release`. Verify registry support for the first publication of the chosen names. The workflow has no long-lived token fallback.
3. Review and merge a release change with one stable version in VERSION, Python setup metadata and package.json. Remove the Python development suffix and npm prerelease suffix. Replace preview-only README language when registry availability is confirmed.
4. Only after release approval, enable the repository variable `CMI_PUBLISH=true`. A pushed v-prefixed version tag must point to a commit reachable from main and match both stable archives. Prereleases fail the tag check.
5. Tag runs repeat native verification and static analysis. The publish jobs require those jobs and the package tests, use the release environment and verify checksums on the downloaded artifacts before publishing the exact checked files.

The repository variable, registry trust and reviewer settings are external configuration. The preview run does not test publishing credentials, perform an upload to either registry or grant a production readiness designation.
