@testset "adjacency" begin
v = trues(3)
src,dest = build_adjacency(v)
@test src == [1,1]
@test dest == [2,3]

bb = BitVector([true, true, true, true, true, false, false])

savefig(plot_tree(bb),"tree_graph.pdf")
end
