# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

using Downloads
using Libdl
using SHA

const REVISION = "c3790d2c8394d961b01cf08ae62e58324863a50c"
const DIGEST = "949787ee4a90bc314dfbde0e688bdf5fa462c4440692b71264b7f48edfe40fe0"

"""Use an explicit source tree, a repository checkout or the verified release sources."""
function source_root(directory)
    haskey(ENV, "CMI_SOURCE") && return abspath(ENV["CMI_SOURCE"])
    root = normpath(joinpath(@__DIR__, "..", "..", ".."))
    isfile(joinpath(root, "lib", "include", "cmi", "cmi.h")) && return root
    get(ENV, "JULIA_PKG_OFFLINE", "false") == "true" &&
        error("Set CMI_SOURCE to the local Cluster Mass Inversion checkout for offline builds")

    url = "https://codeload.github.com/Biglup/cluster-mass-inversion/tar.gz/$REVISION"
    archive = Downloads.download(url, joinpath(directory, "source.tar.gz"))
    bytes2hex(open(sha256, archive)) == DIGEST || error("Unexpected C source archive SHA256")
    prefix = "cluster-mass-inversion-$REVISION"
    run(`tar -xzf $archive -C $directory $prefix/lib`)
    return joinpath(directory, prefix)
end

"""Build the shared C11 numerical core."""
function build(directory)
    lib = joinpath(source_root(directory), "lib")
    headers = joinpath(lib, "include")
    sources = joinpath.(lib, "src", ["prepare.c", "model.c", "cosmology.c", "sample.c", "nfw.c",
                                         "covariance.c", "fit.c", "posterior.c", "scatter.c"])
    all(isfile, sources) || error("Set CMI_SOURCE to the checkout containing lib/src")
    compiler = get(ENV, "CC", "cc")
    shared = Sys.isapple() ? "-dynamiclib" : "-shared"
    output = joinpath(directory, "libcmi." * Libdl.dlext)
    run(`$compiler -std=c11 -O2 -ffp-contract=off -fPIC $shared -I$headers $sources -lm -o $output`)
    cp(output, joinpath(@__DIR__, basename(output)); force=true)
end

mktempdir(build)
