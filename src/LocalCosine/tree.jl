export subtree
hasleft(v::AbstractVector,idx::Int)::Bool = checkindex(Bool,1:length(v),idx << 1)
hasright(v::AbstractVector,idx::Int)::Bool = checkindex(Bool,1:length(v),idx << 1 + 1)
haschildren(v::AbstractVector,idx::Int)::Bool = hasleft(v,idx) && hasright(v,idx)
leftchild(idx::Int)::Int64 = idx << 1
rightchild(idx::Int)::Int64 = idx << 1 + 1
isleft(idx::Int) = iseven(idx)
isright(idx::Int) = isodd(idx)

parentindex(i::Int) = i >> 1

# isleft(i::Int) = isodd(i)
# isright(i::Int) = !isodd(i)

"""
returns the descendant indices of node xᵢ
"""
function subtree(v::BitVector,idx::Int)
    queue = Queue{Int64}()
    push!(queue,idx)
    current_depth = Int64(floor(log2(idx)))
    max_depth = Int64(floor(log2(length(v) + 1))) - 1
    subtree_depth = max_depth - current_depth
    out = Vector{Int64}(undef,1<<(subtree_depth+1) - 1)
    idxs = Iterators.Stateful(eachindex(out))
    while true
        isempty(queue) && break
        curr = popfirst!(queue)
        out[popfirst!(idxs)] = curr
        hasleft(v,curr) && push!(queue, leftchild(curr))
        hasright(v,curr) && push!(queue, rightchild(curr))
    end
    return out
end
subtree_view(v::BitVector,idx::Int) = view(v, subtree(v,idx))
clear_subtree(v::BitVector,idx::Int) = fill!(subtree_view(v,idx),false)

function isterminal(v::BitVector,idx::Int)
    v[idx] == false && return false #node needs to be true to be terminal
    st = subtree(v,idx)
    popfirst!(st) #remove the root node
    Iterators.dropwhile(!,v[st]) |> isempty #drop while false, all descendants must be false so a terminal node will have empty result
end

idxtolevel(idx::Int)::Int64 = idx |> log2 |> floor |> Int64
export leveltoidxs
leveltoidxs(level::Int)::Vector{Int64} = filter(x->idxtolevel(x) == level,1:2^(level+1)-1)

export best_basis
function best_basis(cost_tree::CostTree)
    level = parentindex(lastindex(cost_tree)) |> idxtolevel
    bb = trues(length(cost_tree))
    ct = deepcopy(cost_tree)
    for idx_parent in reverse(1:2^(level+1)-1)
        bb[idx_parent] == false && continue
        idx_right = leftchild(idx_parent)
        idx_left = rightchild(idx_parent)
        v_parent = ct[idx_parent]
        v_left = ct[idx_left]
        v_right = ct[idx_right]
        cost_children = v_left + v_right
        if cost_children < v_parent
            ct[idx_parent] = cost_children
        else
            clear_subtree(bb,idx_left)
            clear_subtree(bb,idx_right)
        end
    end
    return bb
end

export bb_decomposition
function terminal_nodes(bb::BitVector)::Vector{Int64}
    map(i->isterminal(bb,i),eachindex(bb)) |> findall
end
export get_row_columns_bestbasis

function get_row_columns_bestbasis(bb::BitVector,N::Int=1024)
    terminals = terminal_nodes(bb)
    col_indexes = idxtolevel.(terminals) .+1
    row_ranges = map(Base.Fix1(getrowrange,N),terminals)
    ordering = sortperm(row_ranges,by=x->x.start)
    return row_ranges[ordering],col_indexes[ordering]
end


export bb_decomposition
function bb_decomposition(m::AbstractMatrix{Float64},bb::BitVector,N::Int=1024)
    row_ranges,col_idxs = get_row_columns_bestbasis(bb,N)
    mapfoldl(collect,vcat,row_ranges) != 1:N && throw(error("basis does not fully cover interval"))
    out = Vector{Float64}(undef,N)
    for (rr,ci) in zip(row_ranges,col_idxs)
        out[rr] = m[rr,ci]
    end
    return out
end


