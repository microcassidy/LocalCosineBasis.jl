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
        @info "xs:$xs"
        for x in xs
            @info "x:$x"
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
