struct BestBasisTree <: AbstractVector{Bool}
   tr::BitVector
    BestBasisTree(nlevels::Int) = trues(2^(nlevels+1)-1)
end

Base.length(b::BestBasisTree) = length(b.tr)
Base.size(b::BestBasisTree) = size(b.tr)
Base.getindex(b::BestBasisTree,i::Int) = b.tr[idx]
