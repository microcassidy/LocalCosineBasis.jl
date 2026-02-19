export SynthesisPlan
# import .Utils:BinaryTree,bestbasis_treemask
struct SynthesisPlan <: AbstractVector{Tuple{UnitRange,Int64}}
# import Datastructures:Stack

    subsets::Vector{UnitRange}
    dctidx::Vector{Int64}
    function SynthesisPlan(tr::BitVector,N::Int64)
        idxs = findall(!iszero,tr)
        subsets = similar(idxs,UnitRange)
        dctidx = map!(x->log2(x)|>floor|>Int64,idxs) #also are the js
        from = 1
        for idx in eachindex(dctidx)
            sz = div(N,2^dctidx[idx])
            subsets[idx] = from:sz-1
            from += sz
        end
        new(subsets,dctidx)
    end
end
Base.getindex(s::SynthesisPlan,i::Int)::Tuple{UnitRange,dctidx} = (s.subsets[i],s.dctidx[i])
Base.length(s::SynthesisPlan,i::Int) = length(s.subsets)
Base.size(s::SynthesisPlan) = length(s.subsets)
Base.firstindex(s::SynthesisPlan) = 1
Base.lastindex(s::SynthesisPlan) = length(s.subsets)


pairs(s::SynthesisPlan) = zip(s.subsets, s.dctidx)


lsum!(p::Packet) = p.centre[1:length(p.left)] += p.left
rsum!(p::Packet) = p.centre[1:length(p.right)] += p.right

lsum!(b::LocalCosineBasis) = b.packet.centre[1:length(b.packet.left)] += b.packet.left
function rsum!(b::LocalCosineBasis)
    b.packet.centre[lastindex(b.packet.centre)-b.m+1:lastindex(b.packet.centre)] += b.packet.right
end
function lrsum!(b::LocalCosineBasis)
    lsum!(b)
    rsum!(b)
end

struct BestBasisDecomposition <: AbstractVector{Tuple{UnitRange,Int64}}
    bb::BitVector
    row_ranges::Vector{UnitRange}
    col_indices::Vector{Int64}
end
Base.size(v::BestBasisDecomposition) = (length(row_ranges),)
Base.length(v::BestBasisDecomposition) = length(row_ranges)
Base.getindex(v::BestBasisDecomposition) = (row_ranges[i],col_indices[i])

@inline _nodeidx(depth,block)::Int64 = (1 << depth) + block
function synthesis_operator!(out::Vector{Float64}, v::Vector{Float64},
                            lcb::LocalCosineBasis,bb::BitVector)
    fill!(out,0) #NOTE: necessary as algorithm is additive
    nblocks_sig = Int64(length(v) / lcb.N)

    row_ranges,col_idxs = bestbasis_treemask(bb, lcb.N)
    length(col_idxs) != length(row_ranges) && throw(error("depth and block not known for all decomposition segments"))
    @inline m = lcb.m
    tt = length(row_ranges)
    for block_offset in 0:nblocks_sig-1
            for (count,(ri,ci)) in enumerate(zip(row_ranges,col_idxs))
                _update_size!(lcb.packet,length(ri))

                rng = block_offset*lcb.N+1:(block_offset+1)*lcb.N

                vw = @view v[rng]
                ov = @view out[rng]

                fill!(lcb.packet.left,0)
                fill!(lcb.packet.right,0)
                F = lcb.dct_plans[ci]
                # vw[ri] *= sqrt(2)
                set!(CentrePacket,lcb,.5(F * vw[ri])*sqrt(2/length(ri)))
        # out[(idx*block_size)+1:(idx+1)*block_size] = .5(ℱ * lcb.packet.centre)*sqrt(2/length(lcb.packet.centre))

                unfold!(lcb)
                ov[ri] += lcb.packet.centre
                if ri.start == 1
                    unfoldedge!(LeftPacket,lcb)
                    ov[1:m] += lcb.packet.left
                else
                    ov[reverse(ri.start-1-m+1:ri.start-1)] += lcb.packet.left
                end
                if ri.stop == lcb.N
                    unfoldedge!(RightPacket,lcb)
                    ov[reverse(ri.stop-m+1:end)] += lcb.packet.right
                else
                    ov[ri.stop+1:ri.stop+m] += lcb.packet.right
                end
            end
    end
end
