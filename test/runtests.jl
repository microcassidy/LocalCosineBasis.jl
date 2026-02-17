using Test, Random, Plots, LinearAlgebra
using LocalCosine
import LocalCosine:getrowrange
include("test_localcosinebasis.jl")

@testset "row range" begin
    nlevels = 4
    N = 1024

    # levels = log2(idxs) .|> floor .|> Int64
    blocks = []
    for d in 0:nlevels
        nblocks = 2^d
        blocksize = div(1024,2^d)
        for b in 0:nblocks-1
            push!(blocks,b*blocksize+1:(b+1)*blocksize)
        end
    end
    for idx in 1:2^(nlevels+1)-1
        @test getrowrange(1024,idx) == popfirst!(blocks)
    end
end
