using LocalCosine
import LocalCosine:foldedge!,unfoldedge!,fold!,unfold!,LeftPacket,RightPacket,CentrePacket
using DataStructures


@testset "subtree" begin
tr = trues(7)
st = subtree(tr,2)
@test st == [2,4,5]
end


@testset "Orthonormal Bell" begin
    lcb = LocalCosineBasis()
    in = lcb.bell.interior
    ext = lcb.bell.exterior
    mid = ones(1024 - length(in) - length(ext))
    sig = [ext;in;mid;reverse(in);reverse(ext)]
    front = [ext;in]
    back = reverse(front)
    @test ≈(front.^2 + back.^2,ones(length(front));atol=1E-6)
    savefig(plot(sig,title="Orthonormal Bell"),"bell.pdf")
end

@testset "01-folding" begin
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
            @testset "energy conservation num blocks $nb" begin
                for i in 0:nb-1
                    @test sum(abs2,coef_tree[:,1,i+begin]) ≈ sum(abs2,input[1024*i+begin:(i+1)*1024])
                end
            end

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
    # input /= norm(input,2)

    lcb = LocalCosineBasis()
    _cost = zeros(Float64,2^(lcb.max_depth+1)- 1)
    bb = trues(length(_cost))

    coef_tree = zeros(1024,5,1)


    v = zeros(length(input))
    output = zeros(length(input))

    analysis_operator!(coef_tree,lcb,input)

    coef_tree2 = coef_tree .|> quantizedfloat |>collect
    plt = plot(coef_tree2[:,:,1],title="2")
    plt2 = plot(coef_tree[:,:,1],title="1")
    savefig(plot(plt,plt2),"foo.pdf")



    shannon_cost = CostTree(coef_tree,ShannonEntropy())
    @info shannon_cost
    shannon_cost_q = CostTree(coef_tree2,ShannonEntropy())


    bb = best_basis(shannon_cost)
    bb_q = best_basis(shannon_cost_q)

    @info bb
    @info bb_q


    # qs = Q78.(coef_tree)
    # ents = []
    # plot_costtree(shannon_cost_q) |> savefig("bar.pdf")
    Plots.closeall()
    plt = plot_bestbasis(bb)
    xs = range(0,1,1024)
    plot!(plt,xs,input,title="Local Cosine Basis: best basis segmentation",xlabel="time [s]")
    r = [minimum(input),maximum(input)] .|> abs |> maximum
    ylims!(-r,r)

    max_depth = map(i->LocalCosine.isterminal(bb,i),eachindex(bb)) |> findall |> maximum |> LocalCosine.idxtolevel
    # plot_tree!(plt,bb,-5+(max_depth+2),1000.0)
    savefig(plt,"best_basis_segmentation.pdf")

    bb_coefficients = bb_decomposition(coef_tree[:,:,1],bb)



    function ett(c::Accumulator{Int16,Int64})
        N = sum(values(c))
        e = 0
        for cnt in values(c)
            pr = cnt/N
            e += -pr *log2(pr)
        end
        return e
    end
    bb_coefficient_entropy = Q78.(bb_coefficients) |> counter |> ett
    plt1 = plot(bb_coefficients)
    plt3 = plot(10*log10.(abs2.(quantizedfloat.(bb_coefficients))),title="quantized signal db")
    plt2 = plot(10*log10.(abs2.(bb_coefficients)),title="energy db")

    qfs = quantizedfloat.(bb_coefficients)
    nrm = norm(qfs,2)
    normalized = qfs/nrm
    cdf = accumulate(+,normalized)


    plot4 = plot()



    savefig(plot(plt1,plt2,plt3),"ecg_bb_decomposition.pdf")
    @info "best basis coefficient entropy: $bb_coefficient_entropy"



end
