# Binding packages and releases

The [workflow](../.github/workflows/release.yml) follows the build, install and publish sequence of [twdiw-verify](https://github.com/Biglup/twdiw-verify/blob/3f2ef9b1690f01a9e97748c615781c4d72721b09/.github/workflows/release.yml). Package publication is disabled by default.

## Inspect a preview

A pull request, a push to main or a manual run builds both distributions. Open the [workflow runs](https://github.com/Biglup/cluster-mass-inversion/actions/workflows/release.yml), choose the relevant commit and download checked-packages. Artifacts are temporary and may require a signed-in GitHub account. Extract the archive before running `sha256sum -c SHA256SUMS`.

- The Python source distribution contains the native implementation and headers. CI builds a wheel from that archive, installs it and compares JSON and FITS fits. The packaging job uses [auditwheel](https://pypi.org/project/auditwheel/) to produce a manylinux wheel and reruns [conformance](../bindings/python/tests/conformance.py) and the [prediction example](../bindings/python/examples/predict.py) against that repaired wheel. The broader [binding suite](../scripts/bindings.sh), including cross-language comparisons and the documentation examples, runs before repair. The filename gives the supported Python and platform tags. Other platforms have no prebuilt wheel in this workflow.
- The npm tarball embeds the compiled WASM, ESM entry point and TypeScript declarations. CI installs it outside the package tree, type-checks a consumer and exercises both synthetic profiles.
- [Version checks](../scripts/check-version.py) inspect the archives and compare Python and npm preview versions with VERSION. The unit tests and two-bin examples run before artifact upload.

## First publication

The [binding workflow](../.github/workflows/release.yml) generates the archives on a PR, a push to main or a manual run. Only a **pushed release tag** can publish. The workflow does not create a GitHub Release page.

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

**npm.** [Trusted publishing requires an existing package](https://github.com/orgs/community/discussions/215216). Check the registry first. If the package already exists, confirm control of the package before configuring its publisher. For a new package, a maintainer with write access to the `@biglup` scope can publish a reviewed, explicitly approved preview once. This is a real public publication. Use a distinct prerelease version and the `preview` dist-tag to leave the first stable version available.

For the current preview, extract the checked-packages artifact from the intended commit. In the extracted directory, use a current npm CLI and verify exactly which archive will be published.

```sh
sha256sum -c SHA256SUMS
npm whoami
npm publish ./npm/biglup-cluster-mass-inversion-0.1.0-dev.2.tgz --access public --tag preview --provenance=false --dry-run
```

A dry run does not upload anything or establish registry authorization. Only after explicit approval of a public preview, repeat the command without `--dry-run` and complete the registry authentication prompt. The local preview disables CI provenance for this one invocation. The [npm publish command](https://docs.npmjs.com/cli/v11/commands/npm-publish/) accepts the checked tarball directly. Configure [npm trusted publishing](https://docs.npmjs.com/trusted-publishers/) for the existing package before the stable release. Automated publication uses provenance and OpenID Connect. There is no long-lived token fallback.

### Prepare the first stable release

1. Leave `CMI_PUBLISH` unset while reviewing the release PR. Keep [VERSION](../VERSION) at `0.1.0`, remove the `.dev2` suffix in [Python setup](../bindings/python/setup.py) and change [package.json](../bindings/typescript/package.json) from `0.1.0-dev.2` to `0.1.0`. Update the preview installation text, verify names, licenses and supported platforms, and review scientific limitations.
2. Merge the reviewed change and check the **Binding packages** artifacts generated on main. Confirm that both packages have the intended stable version and verify the checksums. The current preview versions fail the [release tag check](../scripts/check-version.py).
3. Once publication is authorized and both publishers are configured, set the Actions repository variable `CMI_PUBLISH=true` **before** pushing the tag. The workflow does not publish on manual dispatch.
4. From the reviewed, signed release checkout, fetch main and compare the full commit ID with the approved commit. Create a signed annotated tag on that exact commit and push only that tag.

```sh
git fetch origin main --tags
git log -1 --format='%H %s' origin/main
# Replace the placeholder with the reviewed full commit ID before proceeding.
git tag -s v0.1.0 APPROVED_COMMIT_SHA -m "Cluster Mass Inversion 0.1.0"
git verify-tag v0.1.0
git push origin refs/tags/v0.1.0
```

5. Review the tag run before approving the `release` environment. The workflow checks ancestry on main, repeats package tests, native verification and static analysis, and checks SHA-256 sums before uploading. Verify both registry pages. If one registry succeeds and the other fails, correct the issue and rerun only the failed job. Do not move the tag or reuse an already published version.

The current preview workflow tests local archives. Registry credentials and the publish jobs remain unverified until a real release.
