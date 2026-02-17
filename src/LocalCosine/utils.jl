function dyadic_length(i::Int64)

    J = floor(log2(i))
    if exp2(J) != i
        throw(ArgumentError("input needs to be a power of two."))
    else
        J
    end
end

parentindex(i::Int) = i >> 1
isleft(i::Int) = isodd(i)
isright(i::Int) = !isodd(i)

function getrowrange(n::T, idx::T) where T<:Integer
    if idx == 1
        return 1:n
    else
        # Get parent node's row range and midpoint of the range.
        # parent_idx = idx
        parent_idx = parentindex(idx)
        parent_rng = getrowrange(n, parent_idx)
        start,stop = (parent_rng.start, parent_rng.stop)
        midpoint = div(start+stop,2)
        L,R = UnitRange(start,midpoint),UnitRange(midpoint+1:stop)
        @assert iseven(length(L)) "$(length(L))"
        @assert iseven(length(R)) "$(length(R))"
        return isodd(idx-1) ? L : R
    end
end



# function entropy(v::Int16,c::Accumulator{Int16,Int64})
#     N = sum(values(c))
#     pr = c[v] / N
#     return - pr * log2(pr)
# end
# entropy(v::AbstractVector{Int16},c::Accumulator{Int16,Int64}) = mapreduce(x->entropy(x,c),+,v)

export bestbasis_coefs!
function bestbasis_coefs!(out::Vector{Float64},tr::Array{Float64,3},bb::BitVector)
    @assert length(out) == size(tr,1) * size(tr,3)
    row_ranges,col_idxs = bestbasis_treemask(bb,1024)
    bs = size(tr,1)
    for (k,sl) in enumerate(eachslice(tr,dims=3)) #split into the decomposition of each block
        for (rr,ci) in zip(row_ranges,col_idxs)
            start = rr.start + (k-1)*bs
            stop = rr.stop + (k-1)*bs

            out[start:stop] = sl[rr,ci]
        end
    end
end

export bestbasis_treemask

function rowranges(sig_length::Int,level::Int)
    nblocks = 2^level
    blocksize = div(sig_length,nblocks)
    return [ block*(blocksize)+1:block*(blocksize+1) for block in 0:nblocks-1]
end

function rowrange(sig_length::Int,level::Int,block::Int)
    nblocks = 2^level
    blocksize = div(sig_length,nblocks)
    return [ block*(blocksize)+1:block*(blocksize+1)]
end


"""
return the indexing scheme for the bestbasis tree
Corresponds to indexing into n×m matrix
n::Integer original signal length
"""
function bestbasis_treemask(bb::BitVector,n::Int)
    bb_idxs = findall(bb)
    row_ranges = Vector{UnitRange}(undef,length(bb_idxs))
    col_idxs = map(x-> Int64(floor(log2(x))) + 1, bb_idxs)
    map!(idx-> getrowrange(n,idx),row_ranges,bb_idxs)
    sp = sortperm(row_ranges,by=x->x.start)
    return row_ranges[sp],col_idxs[sp]
end

export Q78,quantizedfloat,entropy
Q78(x::Float64)::Int16 = floor(x*(2^8)) |> Int16
Q78tofloat(x::Int16)::Float64 = Float64(x) / 256

quantizedfloat(x::Float64)::Float64 = x |> Q78 |> Q78tofloat

export packet
function packet(tr::AbstractMatrix{Float64},d::Int64,b::Int64)
    N = size(tr,1)
    npackets = 2^d
    packet_length = div(N,npackets)

    rng = b*packet_length+1:(b+1)*packet_length
    return view(tr,rng,d+1)
end

