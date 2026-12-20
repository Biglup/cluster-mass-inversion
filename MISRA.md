# MISRA C:2012 engineering record

<img src="assets/misra_c.png" width="100" alt="MISRA C" align="right">

The project targets MISRA C:2012. [scripts/misra/check_misra.sh](scripts/misra/check_misra.sh) checks the production C translation units in lib/src and bindings/typescript/bridge.c, including their project headers. It runs the [Cppcheck open-source MISRA add-on](https://cppcheck.sourceforge.io/misra.php) with style diagnostics enabled and no project suppressions. The baseline uses Ubuntu 24.04 Cppcheck 2.13.0. A deliberate missing declaration in a generated control file must trigger rule 8.4 and a nonzero exit. The production scan then requires an empty diagnostic log. The [general scan](scripts/scan.sh) enables all Cppcheck groups and excludes missing system include reports, unused functions and the tool inventory notice. These exclusions do not apply to the MISRA job.

No rule deviations have been authorized. No proprietary guideline text is redistributed. Tests, demonstrations, generated code, third-party libraries, CFFI glue, analysis harnesses, Python and TypeScript are outside this C guideline scan.

## Review required before claiming compliance

The community add-on covers a subset of guidelines. A clean run records the result for that tool and configuration only. No formal compliance declaration has been made.

1. Establish the applicable edition and amendments, guideline enforcement and recategorization plans, and a per-guideline record covering directives and manual checks.
2. Review each target's preprocessed sources, integer model, floating-point exceptions, math-library behavior and toolchain extensions. The freestanding WASM build imports math functions and uses compiler builtins. Assess the C compiler, host math and generated code separately.
3. Check essential types, fixed-array stack usage, pointer lifetimes and aliasing preconditions, including caller ownership across language boundaries. Evaluate numerical domains and error handling for extreme inputs.
4. Have an independent reviewer reconcile mandatory and required guidelines, document any justified deviations, then produce a compliance summary for a tagged configuration.

Use the [verification record](docs/assurance.md) alongside this analysis. Bounded proofs and tests complement guideline review.

## Reproduce the pull request check

Run `bash scripts/misra/check_misra.sh` from the repository root in the Ubuntu 24.04 tool environment. The [Static Code Analysis workflow](.github/workflows/static-code-analysis.yml) exposes **MISRA C 2012** as a separate check. The `misra-c2012` artifact holds the Cppcheck file inventory, diagnostic log and Markdown summary. A missing translation unit fails the check.

The [reference project](https://github.com/Biglup/twdiw-verify/blob/3f2ef9b1690f01a9e97748c615781c4d72721b09/.github/workflows/static-code-analysis.yml) supplies licensed descriptions through MISRA2012_RULESET and produces a PDF using Biglup's reporting action. Here the scan uses rule identifiers. It runs on every PR including forks, without access to a licensed text or write permissions.

## Generate the optional PDF

The PDF is a separate manual job. The [report generator](scripts/misra/report.py) reads the scan inventory, diagnostic log and control result. It refuses to produce a clean summary on incomplete or inconsistent evidence. The file inventory continues on additional pages as needed. The final page lists rule numbers and categories for reference. Only the production scan provides evidence of findings.

**Historical report warning.** The original PDF for [run 50640229488](https://github.com/Biglup/cluster-mass-inversion/actions/runs/50640229488) contains [fixed examples from the upstream template](https://github.com/Biglup/misra-compliance-github-action/blob/4eddc3a3a4286abed074a8eac20bb797496793bb/pdf/render-suppresions.js#L70-L93). Those examples do not describe this library. Use that run's `misra-c2012` scan artifact for the original results. The local generator omits those examples and makes no individual rule compliance claims.

1. In [Actions secrets](https://github.com/Biglup/cluster-mass-inversion/settings/secrets/actions), check that `MISRA2012_RULESET` is present. The workflow expects an authorized base64-encoded rules file. Keep its contents out of the repository.
2. In [Actions variables](https://github.com/Biglup/cluster-mass-inversion/settings/variables/actions), set the **repository variable** `CMI_MISRA_PDF` to `true`. It is independent of the publication setting.
3. Open [Static Code Analysis](https://github.com/Biglup/cluster-mass-inversion/actions/workflows/static-code-analysis.yml), choose **Run workflow**, select **main** and run it. This job is skipped on pushes, pull requests and dispatches from other refs.
4. Open the successful run and download `misra-report-<short commit>` under **Artifacts**. The separate `misra-c2012` artifact holds the scan diagnostics and inventory.

Only identifiers and categories are extracted from the authorized catalogue. The workflow uploads the generated PDF separately from the scan diagnostics. The [logo](assets/misra_c.png) uses the same path as the other Biglup projects. To disable future PDF runs, remove the variable or set it to `false`. PR checks continue to run.
