export LPCost,CostTree

abstract type AbstractCost end
struct Cost
    f::Function
end

function _normp(p::Int,v::AbstractVector{T},nrm::T=one(T)) where T <: Float64
    _sum = zero(T)
    for idx in eachindex(v)
        _sum += ( abs(v[idx]) / nrm )^p
    end
    return _sum
end

struct LPCost <: AbstractCost
    p::Int
    cost::Function
    LPCost(p::Int=2) = new(p,Base.Fix1(_normp,p))
end
(l::LPCost)(v::AbstractVector{Float64},nrm::Float64=1.0) = l.cost(v/nrm)


function nodesum(m::AbstractMatrix{Float64},f::Function=identity)
    out = lcbsimilarcosttree(m)
    idxs = Stateful(eachindex(out))
    N = size(m,1)
    D = size(m,2) -1
    for d in 0:D
        nblocks = 2^d
        for b in 0:nblocks-1
            t = sum(f,packet(m,d,b))
            out[popfirst!(idxs)] = t
        end
    end
    return out
end



export ShannonEntropy
struct ShannonEntropy <: AbstractCost end
pns(x_abs2::Float64,nrm::Float64) = x_abs2 / nrm
pn(x::Float64,nrm::Float64) = abs2(x) / nrm

function _entropy(x::T,ssq::T) where {T <: Float64}
    pr = max(eps(T),abs2(x)/ssq)
    -pr*log2(pr)
end

function (f::ShannonEntropy)(m::AbstractArray{Float64,3})
    out = lcbsimilarcosttree(m)

    # v = abs2.(m) |> x-> dropdims(x,dims=3)
    nrm2 = sum(abs2,m[:,1])


    f = Base.Fix{2}(_entropy,nrm2)
    return nodesum(dropdims(m,dims=3),f)
end

export L1Cost
struct L1Cost <: AbstractCost end
function (f::L1Cost)(m::AbstractArray{Float64,3})
    out = lcbsimilarcosttree(m)
    nrm = norm(m[:,1],2)
    return nodesum(dropdims(m,dims=3)/nrm,abs)
end



lcbsimilarcosttree(arr::AbstractArray{T}) where T <: Float64 = zeros(T,2^size(arr,2) - 1)
abstract type BinaryTree{T} <: AbstractVector{T} end
struct CostTree{Float64,T} <: BinaryTree{Float64} where T<:AbstractCost
    tr::Vector{Float64}
    function CostTree(coef_tree::AbstractArray{Float64,3},method::T) where {T <: AbstractCost}
        v = method(coef_tree)
        @assert all(v.>0)
        new{Float64,T}(v)
    end
end
#     tr::Vector{Float64}
#     function CostTree(coef_tree::AbstractArray{T},c::M = LPCost()) where {T <:Float64,M <:AbstractCost}
#         (ndims(coef_tree) > 3 || ndims(coef_tree) == 1) && throw(error("ndims must be 2 or 3"))
#         tr = lcbsimilarcosttree(coef_tree)
#         cost!(tr,coef_tree,c)
#         if ndims(coef_tree) == 3 && size(coef_tree,3) > 1
#             tr /= size(coef_tree,3)
#         end
#         new{T,M}(tr)
#     end
# end

Base.size(c::CostTree) = size(c.tr)
Base.length(c::CostTree) = length(c.tr)
Base.getindex(c::CostTree,idx::Int) = c.tr[idx]
Base.setindex(c::CostTree,v::Float64,i::Int) = setindex(c.tr,v,i)
Base.setindex!(c::CostTree,v::Float64,i::Int) = setindex!(c.tr,v,i)
function cost!(cost_tr::Vector{T},coef_tree::AbstractArray{T,3},cost::C) where {T <: Float64, C <: AbstractCost}
    for sl in eachslice(coef_tree,dims=3)
        cost!(cost_tr,sl,cost)
    end
end
function cost!(cost_tr::Vector{T},coef_tree::AbstractMatrix{T},cost_func::C) where {T <: Float64, C <: AbstractCost}
    max_depth = size(coef_tree,2)-1
    idxs  = Stateful(eachindex(cost_tr))
    nrm = norm(coef_tree[:,1],2)
    for d in 0:max_depth
        nblocks = 2^d
        for b in 0:nblocks-1
            pkt = packet(coef_tree,d,b)
            cost_tr[popfirst!(idxs)] += cost_func(packet(coef_tree,d,b),nrm)
        end
    end
    @assert isempty(idxs)
end

function Base.show(io::IO,tr::T) where T <: BinaryTree
    println(typeof(tr))
    pptr(tr)
end

function pptr(arr::T, idx::Int=1, prefix::String="", is_last::Bool=true) where T <: BinaryTree
    idx > length(arr) && return

    println(prefix, is_last ? "└── " : "├── ", arr[idx])

    left_idx = 2 * idx
    right_idx = 2 * idx + 1

    has_left = left_idx <= length(arr)
    has_right = right_idx <= length(arr)

    if has_left
        pptr(arr, left_idx, prefix * (is_last ? "    " : "│   "), !has_right)
    end

    if has_right
        pptr(arr, right_idx, prefix * (is_last ? "    " : "│   "), true)
    end
end
