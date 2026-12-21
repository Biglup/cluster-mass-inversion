# Binding packages and releases

The Python and npm packages are prepared for the first 0.1.0 research release. Both packages await publication. The [workflow](../.github/workflows/release.yml) runs on pull requests, pushes to main, version tags and manual requests. Only a pushed release tag can trigger automated publication.

## Verify the archives

Choose the reviewed commit in [Binding packages](https://github.com/Biglup/cluster-mass-inversion/actions/workflows/release.yml). Download **checked-packages**, extract it and verify all eight entries from the extracted directory. Use `sha256sum -c SHA256SUMS` on Linux or `shasum -a 256 -c SHA256SUMS` on macOS. Stop if any checksum fails.

| Contents | Checks before upload |
| --- | --- |
| Python source distribution with C sources and headers | Build from the archive, install in isolation, compare JSON and FITS fits and run the [binding suite](../scripts/bindings.sh) including documentation examples |
| CPython 3.11, 3.12 and 3.13 wheels for Linux x86_64 | Repair with [auditwheel](https://pypi.org/project/auditwheel/), install the repaired manylinux wheel and run [conformance](../bindings/python/tests/conformance.py) and [prediction](../bindings/python/examples/predict.py) on Linux |
| CPython 3.11, 3.12 and 3.13 wheels for macOS arm64 | Install and run the same checks on Apple silicon |
| npm tarball with WebAssembly, ESM and TypeScript declarations | Install the packed tarball outside the source tree, type-check a consumer and exercise both synthetic profiles |

The Linux 3.12 job supplies the source archive for all five other wheels. The [collector](../scripts/release.py) verifies each runner's checksums and wheel tags before assembling the final distribution. [Metadata checks](../scripts/check-version.py) compare package names, versions, licenses and notices. Run `python3 scripts/test_release.py` on Linux to test the collector offline.

Follow the [Python](../bindings/python/README.md) or [npm](../bindings/typescript/README.md) installation instructions. The [Rust 1.85](../bindings/rust/README.md) and [Julia 1.10](../bindings/julia/README.md) source packages have independent Linux checks. Neither is uploaded to a registry by this workflow.

## Automated publication

### Configure one trusted publisher per registry

Use the following exact identifiers. A GitHub environment named `release` is separate from the [repository variable](https://github.com/Biglup/cluster-mass-inversion/settings/variables/actions) that enables publication. Configure [environment protection](https://github.com/Biglup/cluster-mass-inversion/settings/environments) with required reviewers and deployment restrictions for release tags before enabling publication.

| Field | Value |
| --- | --- |
| GitHub owner | `Biglup` |
| Repository | `cluster-mass-inversion` |
| Workflow filename | `release.yml` |
| Environment | `release` |
| PyPI project | `cluster-mass-inversion` |
| npm package | `@biglup/cluster-mass-inversion` |

**PyPI.** If the project is new, add a [pending publisher](https://pypi.org/manage/account/publishing/) using these identifiers. PyPI [creates the project on first successful publication](https://docs.pypi.org/trusted-publishers/creating-a-project-through-oidc/). A pending publisher does not reserve the name.

**npm.** Confirm control of the `@biglup` scope and configure [trusted publishing](https://docs.npmjs.com/trusted-publishers/) in the package settings. If the package does not exist, follow the [manual first publication](#manual-first-publication) procedure before configuring trusted publishing for later versions. The workflow uses OpenID Connect and requests npm provenance.

### Sign and push the release tag

1. Keep `CMI_PUBLISH` unset while reviewing the release. Confirm [VERSION](../VERSION), the [Python distribution](../bindings/python/setup.py) and [npm manifest](../bindings/typescript/package.json) agree on `0.1.0`. Review the research limitations, licenses and supported platforms.
2. After merge, verify the checksums of the main build and test both local packages. Confirm the native, static analysis, Rust and Julia checks passed.
3. Once both publishers are configured and publication is authorized, set the repository variable `CMI_PUBLISH=true` before pushing the tag. Manual dispatch cannot publish.
4. Fetch main and compare the full commit ID with the reviewed release commit. Replace `APPROVED_COMMIT_SHA` with that ID. Sign and verify the annotated tag locally, then push only the tag.

```sh
git fetch origin main --tags
git log -1 --format='%H %s' origin/main
git tag -s v0.1.0 APPROVED_COMMIT_SHA -m "Cluster Mass Inversion 0.1.0"
git verify-tag v0.1.0
git push origin refs/tags/v0.1.0
```

5. Verify the tag signature and commit again before approving the `release` environment. The workflow checks ancestry on main and tag agreement with both packages. It reruns all package checks, native verification and static analysis. Each publisher verifies the manifest digest and all eight archives before upload.
6. Check both registry pages and unset `CMI_PUBLISH` after success. If one registry fails, correct the problem and rerun only the failed job. Never move the tag or reuse a published version.

## Manual first publication

If trusted publishing is unavailable, keep `CMI_PUBLISH` unset for both registries. Obtain explicit authorization for manual publication. Follow the review and [signed tag steps](#sign-and-push-the-release-tag) above, skipping the step that enables automated publication. Verify the tag signature and commit, wait for all checks on the tag to pass and [verify the archives](#verify-the-archives) from that exact tag run. Use a clean directory containing only the eight listed archives and their manifest.

For PyPI, use a maintainer account with [Twine](https://twine.readthedocs.io/en/stable/) configured for the intended project. For npm, confirm the signed-in account has permission to publish to `@biglup`. Inspect both packages before uploading.

```sh
python3 -m twine check --strict python/*
npm whoami
npm publish ./npm/biglup-cluster-mass-inversion-0.1.0.tgz --access public --provenance=false --dry-run
```

The following commands make the approved archives public. Run each only for an authorized, unpublished version. The manual npm upload has no CI provenance.

```sh
python3 -m twine upload --repository pypi python/*
npm publish ./npm/biglup-cluster-mass-inversion-0.1.0.tgz --access public --provenance=false
```

Verify the published files on each registry. Configure trusted publishing for subsequent releases. Never rebuild or overwrite an already published version.
