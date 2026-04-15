fftwsimilar(sz) = Array{Float64}(undef,sz...)

import FFTW:r2r
import Base:*
# *(ℱ::r2rFFTWPlan,v::AbstractVector{T}) where {T <: Real} = length(v) |> N-> ℱ * (sqrt(2/4N)*v)


export dctiv
function dctiv(x::Vector{Float64})
    N = length(x)
    # exp.(.5*(log(2) - log(4N)) .+ log.(x))
    FFTW.r2r(sqrt(2/4N)*x,FFTW.REDFT11)
end

function plan_dct_iv(n,max_depth::Integer)::Vector{r2rFFTWPlan}
    plans::Vector{DCT_T} = [plan_r2r(fftwsimilar(n ÷ 2^j),REDFT11) for j in 0:max_depth]
end
