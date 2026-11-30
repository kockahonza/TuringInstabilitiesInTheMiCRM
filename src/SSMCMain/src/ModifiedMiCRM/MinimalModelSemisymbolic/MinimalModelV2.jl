"""Kept as a separate module for backward compatibility"""
module MinimalModelV2

using Reexport
@reexport using ..ModifiedMiCRM

Base.@kwdef struct MMParams{F}
    K::F
    m::F
    c::F
    l::F
    d::F = c
    k::F = 0.0
    r::F = 1.0
end
export MMParams

function mmp_to_mmicrm(mmp::MMParams{F}, args...; kwargs...) where {F}
    D = fill(0.0, 1, 2, 2)
    D[1, 2, 1] = 1
    BMMiCRMParams(
        [1.0], [1.0, 1.0],
        [mmp.m],
        [mmp.K, 0.0], [mmp.r, mmp.r],
        [mmp.l mmp.k], [mmp.c mmp.d], D,
        args...; kwargs...
    )
end
export mmp_to_mmicrm
function mmp_to_smmicrm(mmps::MMParams{F}; DN=1e-12, DI=1.0, DR=1e-12, kwargs...) where {F}
    mmicrm_params = mmp_to_mmicrm(mmps; kwargs...)
    BSMMiCRMParams(mmicrm_params, SA[DN, DI, DR])
end
export mmp_to_smmicrm

end
