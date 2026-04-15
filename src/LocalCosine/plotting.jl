export plot

function dyadicgrid!(p::Plot,c::CoefTree)
    N = size(c,1)
    D = size(c,2) - 1
    #the zero offsets are measured by finding the maximal points in each layer and accumulating them negatively
    zero_offsets = accumulate(-,[0 ; map(x->maximum(abs.(x)),eachcol(c[:,1:end-1]))])
    hline!(p, zero_offsets)
    #the vertical lines all have the same endpoint and start at the zero offset starting from the second offset
    #as the 0ᵗʰ layer has no splitting
    y1 = zero_offsets[end]
    visited = Set{Int64}()
    for d in 1:D
        nblocks = 2^d
        blocksize = div(N,nblocks) |> Int64
        xs = (1:nblocks-1).* blocksize |> filter(x->!(x ∈ visited))
        for x in xs
            plot!(p,[x,x],[zero_offsets[d],y1],color=:gray,alpha=0.5)
            push!(visited,x)
        end
    end
    yticks!(p,zero_offsets,["level $(idx-1)" for idx in eachindex(zero_offsets)])
end
function plot(c::CoefTree{Float64})
    plt = plot()
    dyadicgrid!(plt,c)
    zero_offsets = accumulate(-,[0 ; map(x->maximum(abs.(x)),eachcol(c[:,1:end-1]))])
    for (idx,col) in enumerate(eachcol(c))
        plot!(plt, col .+ zero_offsets[idx],color=:black,label=nothing)
    end
    return plt
end

export plot_costtree
function plot_costtree(c::T) where{T <: BinaryTree}
    levels = idxtolevel(length(c))
    N = 1024
    out = zeros(Float64,(levels+1,N))
    for l in 0:levels
        idxs = leveltoidxs(l)
        block_size = div(N,length(idxs))
        for b in 0:length(idxs)-1
            v = c[b+begin]
            rng = b*block_size+1:(b+1)*block_size
            fill!(view(out,size(out,1)-l, rng),v)
        end
    end
    heatmap(out)
    yticks!(1:5,["level $x" for x in reverse(0:4)])
end

export plot_bestbasis,plot_bestbasis!
function plot_bestbasis(bb::BitVector,N::Int=1024,offset::Int=0,sample_rate::Int=1)
    plt = plot()
    plot_bestbasis!(plt,bb,N,offset,sample_rate)
    return plt
end

function plot_bestbasis!(plt::Plot,bb::BitVector,N::Int=1024,offset::Int=0,sample_rate::Int=1)
    row_ranges,_ = get_row_columns_bestbasis(bb,N)
    startstop = [row_ranges[begin].start;map(x->x.stop,row_ranges)] .- 1.0
    offset != 0
    if offset != 0
        for i in eachindex(startstop)
            startstop[i] += offset
        end
    end
    if sample_rate != 1
        for i in eachindex(startstop)
            startstop[i] /= sample_rate
        end
    end
    vline!(plt,startstop,style=:dash,color=:gray,label="time-frequency windows")
end


export build_adjacency
function build_adjacency(v::BitVector)
    q = Queue{Int64}()
    push!(q,firstindex(v))
    src = Int64[]
    dest = Int64[]
    terminal = Bool[]
    while !isempty(q)
        source = popfirst!(q)
        if haschildren(v,source)
            left = leftchild(source)
            right = rightchild(source)

            push!(src,source)
            push!(dest,left)

            push!(src,source)
            push!(dest,right)

            !isterminal(v,left) && push!(q,left)
            !isterminal(v,right) && push!(q,right)
        end
    end
    return src,dest
end


function plotedge!(plt::Plot,bb::BitVector,src::Int64,dest::Int64,y_offset::Int=0,scale::Float64=1.0)
    top = 5 + y_offset
    ysrc = top - idxtolevel(src)
    ydest = top - idxtolevel(dest)

    xsrc = getrowrange(1024, src) |> x-> length(x)/2 + (x.start - 1)
    xdest = getrowrange(1024, dest) |> x-> length(x)/2 + (x.start-1)
    plot!(plt,[xsrc,xdest]/scale,[ysrc,ydest],color=:black,label=nothing)
    if isterminal(bb,dest)
        scatter!(plt,[xdest],[ydest],color=:black,label=nothing)
    end
end
export plot_tree,plot_tree!
function plot_tree!(plt::Plot,bb::BitVector,y_offset::Int=0,scale::Float64=1.0)
    src,dest = build_adjacency(bb)
    for (s,d) in zip(src,dest)
        plotedge!(plt,bb,s,d,y_offset,scale)
    end
end
function plot_tree(bb::BitVector,y_offset::Int=0,scale::Float64=1.0;kwargs...)
    plt = plot(;kwargs...)
    plot_tree!(plt,bb,y_offset,scale)
    return plt
end
