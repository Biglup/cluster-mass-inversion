# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

using ClusterMassInversion

"""Predict a synthetic escape amplitude at 2.5 physical Mpc/h."""
function example()
    profile = prepare(kind="synthetic", source="Two-bin installation example",
                      sigma=34.2, fg=1.0, edges=[0.3, 0.7], velocity_radii=[2.5],
                      calibration=[0.75 0.85; 0.68 0.78; 19 21; 0.2 0.4],
                      aperture=zeros(0, 2), shear=[0.1 0.05], counts=[20 1],
                      amplitude=[900 100])
    parameters = [0.25, 0.15, 0.001, 1.3, 7, 0.8, 0.72, 20, 0.35]
    row = predict(profile, parameters)
    @assert isapprox(row[end], 629.627; atol=0.001)
    println("Predicted escape amplitude at 2.5 Mpc/h = ", round(row[end]; digits=3), " km/s")
end

example()
