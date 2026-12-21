# Cluster Mass Inversion for Julia

`ClusterMassInversion` 0.1.0 evaluates calibrated radial profiles with the native C11 model. It provides forward predictions, signed spherical masses and flat cosmology distances. The package accepts independent measurement errors. The development checkout adds sampling and NFW inference. The instructions below for installing 0.1.0 refer to the published scope.

## Compare fits in the development checkout

Follow the [file interchange guide](../README.md#file-interchange) for the weak profile. From the repository root run `julia --project=bindings/julia bindings/julia/deps/build.jl` and start `julia --project=bindings/julia`.

```julia
using ClusterMassInversion
values = parse.(Float64, split(read("output-weak/profile.txt", String)))
model = Profile("synthetic", "Weak reference", true, values)
lens = fit(model; velocities=false)
joint = fit(model; mass_radii=[0.5, 1.0, 2.5])
println(round(lens.density[end].sd / joint.density[end].sd; digits=3))
```

The third argument to `Profile` is the fixed-calibration flag from the JSON sidecar. The typed `prepare` constructor works too. A joint fit is the default. Set `physical_only` or `fixed_depletion` on the joint branch. Both branches accept `exact_annuli`. With `keep_draws=true`, each column in `draws` contains one native prediction row. Check `rhat`, `bulk_ess`, `velocity_diagnostics` and `mass_bands`.

Use `compose_covariance(joint.covariance; lss, intrinsic)` to form a total covariance. Pass the edges, convergence and total matrix to `fit_nfw` or `nfw_posterior` with both critical densities as keywords. Posterior weights have mass rows and concentration columns. See the [halo and interval tests](test/runtests.jl).

## Install

Use Julia 1.10 or later and a GCC-compatible C11 compiler on Linux or macOS. The build uses `cc` by default. Set `CC` to the compiler executable to change it. Only Julia standard libraries are required.

Install the package from the signed release tag in a Julia project. This works independently of the [General registration request](https://github.com/JuliaRegistries/General/pull/181570).

```julia
using Pkg
Pkg.add(url="https://github.com/Biglup/cluster-mass-inversion.git", subdir="bindings/julia", rev="v0.1.0")
Pkg.build("ClusterMassInversion")
```

The build first uses the repository root specified by `CMI_SOURCE`, then looks for the native library in the containing checkout. When installed separately without either source, the build downloads the archive of revision `c3790d2c8394d961b01cf08ae62e58324863a50c`, checks its SHA256 and extracts the library with `tar`. Set `CMI_SOURCE` to an absolute checkout path before `Pkg.add` for an offline native build. Loading and calling the package require no network access.

For a checkout, run the following commands from `bindings/julia`. For a standalone copy of this directory, first export `CMI_SOURCE=/absolute/path/to/cluster-mass-inversion` pointing to the same native revision.

```sh
export JULIA_PKG_OFFLINE=true
julia --startup-file=no --project=. deps/build.jl
julia --startup-file=no --project=. test/runtests.jl
julia --startup-file=no --project=. examples/predict.jl
```

In a checkout, `bash check.sh` also checks the shared numerical references, builds a separate package and runs a consumer in a clean directory. Reading the repository's JSON references uses Python 3 and its standard library.

## Predict a synthetic profile

```julia
using ClusterMassInversion

profile = prepare(kind="synthetic", source="Two-bin installation example",
                  sigma=34.2, fg=1.0, edges=[0.3, 0.7], velocity_radii=[2.5],
                  calibration=[0.75 0.85; 0.68 0.78; 19 21; 0.2 0.4],
                  aperture=zeros(0, 2), shear=[0.1 0.05], counts=[20 1],
                  amplitude=[900 100])
parameters = [0.25, 0.15, 0.001, 1.3, 7, 0.8, 0.72, 20, 0.35]
row = predict(profile, parameters)
println(row[end])
mass = spherical_mass(profile, parameters, [0.3, 0.7, 2.5])
geometry = distances(0.21)
```

The final amplitude is about 629.627 km/s. Keep the original data and prepare a new `Profile` after upgrading. Reuse the prepared profile for repeated evaluations.

## Inputs and outputs

Declare `kind` as `"synthetic"` or `"observed"` and provide a nonempty `source`. Convert all inputs to finite plain numbers in these units before constructing arrays. Use booleans for switches.

| Input | Meaning and units |
| --- | --- |
| `edges` | K strictly increasing physical radii in (0, 20) Mpc/h |
| `velocity_radii` | V strictly increasing physical radii in (2, 20) Mpc/h |
| `sigma`, `fg` | Positive critical surface density in 10^14 h solar masses/Mpc^2 and dimensionless shear moment ratio of at least one |
| `calibration` | Four low/high rows for Wg, Wmu, n0 and alpha. Use `fixed=true` for fixed calibration. |
| `aperture` | S projected masses in 10^14 solar masses/h at the first S edges |
| `shear`, `counts` | W reduced shears and W counts per square arcminute, with W = K - S - 1 |
| `amplitude` | V projected escape amplitudes in km/s |

Each measurement matrix has the value in column 1 and its positive final standard error in column 2. Use `zeros(0, 2)` for an empty aperture channel. Supply 2 to 64 edges, at least one weak annulus and 1 to 32 velocity sites. With D = S + 2W + V measurements, the expanded size 13 + K + 2D + 2V(K + 101) must fit in 8192 doubles.

Supply K dimensionless convergences in disk and annular order, then exterior convergence, exterior slope, depletion, Wg, Wmu, n0 and alpha. Every prediction uses all K + 7 supplied coordinates, including the four calibration values in fixed mode. Within the returned vector, indices `1:K+7` repeat the parameters. The remaining blocks give K projected masses, V spherical masses and predicted aperture, shear, count and amplitude measurements in input order.

Use `predict(profile, parameters; exact_annuli=true)` for continuous annular areas. `velocities=false` zeros the spherical masses and amplitudes while retaining the input requirements.

`spherical_mass` takes 1 to 1024 increasing radii in (1e-8, 20) Mpc/h. Its `mass` and `shell_mass` fields retain signed enclosed masses and successive differences in 10^14 solar masses/h. The `negative_mass` and `drop` flags use a threshold of -1e-9. A coarse grid can miss a decline between evaluation sites.

`distances(z, omega_m=0.3089)` accepts redshifts from 0 to 20000 and matter fractions from 0 to 1. It returns `comoving` and `angular_diameter` in Mpc/h and `rho_critical` in 10^14 h^2 solar masses/Mpc^3.

See [LICENSE](LICENSE) and [NOTICE](NOTICE) for the Apache-2.0 terms and attribution.
