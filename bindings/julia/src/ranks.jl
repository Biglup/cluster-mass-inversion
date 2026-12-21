# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Invert the normal CDF on the finite range of Blom scores for 4000 draws."""
function normal_score(rank)
    target = (rank-0.375)/(DRAWS+0.25) - 0.5
    low, high = 0.0, 4.0
    for _ in 1:46
        x = (low+high)/2
        area = 0.5 * ccall((:erf, Base.Math.libm), Cdouble, (Cdouble,), x/sqrt(2))
        if area < abs(target)
            low = x
        else
            high = x
        end
    end
    return sign(target)*low
end

# Half-integer ranks include every possible size of tie.
const NORMAL_SCORES = [normal_score(i/2) for i in 2:2*DRAWS]

function rank_scores(values)
    order = sortperm(values)
    output = similar(values,Float64)
    first = 1
    while first <= DRAWS
        last = first
        while last < DRAWS && values[order[first]] == values[order[last+1]]
            last += 1
        end
        output[order[first:last]] .= NORMAL_SCORES[first+last-1]
        first = last+1
    end
    return reshape(output, HALF, SPLITS)
end

function rank_variance(values)
    scores = rank_scores(values)
    means = sum(scores; dims=1) ./ HALF
    centered = scores .- means
    within = sum(abs2, centered)/(SPLITS*(HALF-1))
    between = sum(abs2, means .- sum(means)/SPLITS)/(SPLITS-1)
    pooled = within*(HALF-1)/HALF + between
    rhat = iszero(pooled) ? 1.0 : sqrt(pooled/within)
    return (; rhat, within, pooled, centered)
end

function correlation(stats, lag)
    lag == 0 && return 1.0
    total = 0.0
    for chain in eachcol(stats.centered), i in 1:HALF-lag
        total += chain[i] * chain[i+lag]
    end
    return 1 - (stats.within - total/DRAWS)/stats.pooled
end

"""Maximum of rank and folded split R-hat with initial monotone paired-lag ESS."""
function rank_diagnostics(values)
    stats = rank_variance(values)
    stats.pooled == 0 && return (1.0, 0.0)
    median = percentile(sort(values),0.5)
    folded = rank_variance(abs.(values .- median))
    total, previous = 0.0, Inf
    for lag in 0:2:HALF-1
        previous = min(previous, correlation(stats,lag)+correlation(stats,lag+1))
        previous <= 0 && break
        total += previous
    end
    return (max(stats.rhat, folded.rhat), DRAWS/max(1,2*total-1))
end
