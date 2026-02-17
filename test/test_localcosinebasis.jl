using LocalCosine
import LocalCosine:foldedge!,unfoldedge!,fold!,unfold!,LeftPacket,RightPacket,CentrePacket


# function pretty_print_tree(arr::Vector{T}, idx::Int=1, prefix::String="", is_last::Bool=true) where T
#     idx > length(arr) && return

#     println(prefix, is_last ? "└── " : "├── ", arr[idx])

#     left_idx = 2 * idx
#     right_idx = 2 * idx + 1

#     has_left = left_idx <= length(arr)
#     has_right = right_idx <= length(arr)

#     if has_left
#         pretty_print_tree(arr, left_idx, prefix * (is_last ? "    " : "│   "), !has_right)
#     end

#     if has_right
#         pretty_print_tree(arr, right_idx, prefix * (is_last ? "    " : "│   "), true)
#     end
# end


@testset "folding" begin
    input = rand(Float64, 1024)

    lcb = LocalCosineBasis()
    fill!(lcb.packet.left,0)
    fill!(lcb.packet.right,0)
    copyto!(lcb.packet.centre,input)

    foldedge!(LeftPacket,lcb)
    foldedge!(RightPacket,lcb)

    unfold!(lcb)
    unfoldedge!(LeftPacket,lcb)
    unfoldedge!(RightPacket,lcb)
    lcb.packet.centre[1:lcb.m] += lcb.packet.left
    lcb.packet.centre[reverse(end-lcb.m+1:end)] += lcb.packet.right

    savefig(plot(lcb.packet.centre),"unfolded_centre.pdf")
    @test lcb.packet.centre ≈ input
end

@testset "LocalCosineBasis" begin
    @test_throws ArgumentError LocalCosineBasis(1023)
end
@testset "analysis/synthesis" begin
    max_blocks = 2
    lcb = LocalCosineBasis()
    _cost = zeros(Float64,2^(lcb.max_depth+1)- 1)
    bb = BitVector(undef,length(_cost))
    tr = zeros(1024,5,5)
    for nb in 1:max_blocks
        bottom = Int(1)
        for i in 0:lcb.max_depth-1
            coef_tree = zeros(Float64,1024,lcb.max_depth+1,nb)
            sz = 1 << i
            coef_tree = zeros(Float64,1024,lcb.max_depth+1,nb)
            bb .= false
            fill!(_cost,0.0)

            input = randn(Float64,1024*nb)
            # input = ones(Float64,1024*nb)
            output = zeros(length(input))


            bb[bottom:bottom+sz-1] .= true #fill the iᵗʰ level decomposition for the 'best basis'
            bottom += sz

            v = zeros(length(input)) #coefficient vector formed from best basis

            analysis_operator!(coef_tree,lcb,input)

            bestbasis_coefs!(v,coef_tree,bb)
            synthesis_operator!(output,v,lcb,bb)

            d = output - input
            savefig(plot(d),"temp.pdf")
            @test ≈(input,output;atol=10^-5)

            @testset "2 level valid $nb" begin
                bb .= false
                fill!(v,0)
                bb[1:5] = [false,false,true,true,true]
                bestbasis_coefs!(v,coef_tree,bb)
                synthesis_operator!(output,v,lcb,bb)
                @test ≈(output,input;atol=10^-5)
            end
        end
    end
end


const seed = Int64(27)
include("ecg_sig.jl")


@testset "cost" begin
    nblocks = 5
    # rng = Xoshiro(seed)

    input = Float64.(ecg_data)
    input /= norm(input,2)

    lcb = LocalCosineBasis()
    _cost = zeros(Float64,2^(lcb.max_depth+1)- 1)
    bb = trues(length(_cost))

    coef_tree = zeros(1024,5,1)


    v = zeros(length(input))
    output = zeros(length(input))


    analysis_operator!(coef_tree,lcb,input)

    Plots.closeall()
    plt=plot()

    cost = CostTree(coef_tree)
    # @info cost

    ct = CoefTree(coef_tree[:,:,1])
    savefig(plot(ct),"coef_tree.pdf")

    mallat_cost = CostTree(coef_tree,MallatCost())
    @info mallat_cost




    # for (idx,col) in enumerate(eachcol(coef_tree[:,:,1]))
    #     plt = plot!((idx-1)*1024+1:idx*1024,10*log10.(abs.(col)),label="L$(idx-1)",alpha=0.4)
    # end

    # xlims!((0,1024))
    # savefig(plt,"decompostion_ecg.pdf")

    # cost = cost_test(coef_tree)
    # pretty_print_tree(cost)
    # for (idx,col) in enumerate(eachcol(coef_tree[:,:,1]))
    #     qs = quantile(10*log10.(abs.(col)), range(0, stop = 1, length = 5))
    # end

    # qs = Q78.(coef_tree[:,end,1])
    # vs = Q78.(coef_tree[:,:,1])

    # counts = map(x->counter(x),eachcol(vs))
    # bb = bestbasistreeall(coef_tree, BB())
    # p1 = plot_tfbdry2(bb)
    # savefig(p1,"foo.pdf")
end
