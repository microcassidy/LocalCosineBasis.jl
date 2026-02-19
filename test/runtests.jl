using Test, Random, Plots, LinearAlgebra
using LocalCosine
import LocalCosine:getrowrange
using FFTW

@testset "DCTIV" begin
    function dctiv(x::Vector{Float64})
        N = length(x)
        FFTW.r2r(sqrt(2/4N)*x,FFTW.REDFT11)
    end
    max_len = 1024
    input = rand(Float64, max_len)
    for d in 0:4
        l = div(max_len,2^d)
        t = input[1:l]
        F = dctiv(t)
        @test sum(abs2,F) ≈ sum(abs2,t)
        @test dctiv(F) ≈ t
    end
end

@testset "impulse" begin
savefig(impulse(),"impulse.pdf")
end
# return
# include("test_localcosinebasis.jl")

# @testset "row range" begin
#     nlevels = 4
#     N = 1024

#     # levels = log2(idxs) .|> floor .|> Int64
#     blocks = []
#     for d in 0:nlevels
#         nblocks = 2^d
#         blocksize = div(1024,2^d)
#         for b in 0:nblocks-1
#             push!(blocks,b*blocksize+1:(b+1)*blocksize)
#         end
#     end
#     for idx in 1:2^(nlevels+1)-1
#         @test getrowrange(1024,idx) == popfirst!(blocks)
#     end
# end
