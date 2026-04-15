h(b::OrthonormalBell,len::Int) = [b.interior;ones(len-2*length(b.interior));reverse(b.interior)]
export impulse

F(x::Matrix{Float64}) = r2r(x,REDFT11)
Fv(v::Vector{Float64}) = r2r(v,REDFT11)
function impulse()
    N = 1024
    m = div(N,1 << (4 + 1)) #half skirt filter size
    b = OrthonormalBell(m)
    levels = 4
    plts = []

    lcb = LocalCosineBasis()
    lcb.packet.left = b.exterior
    lcb.packet.right = reverse(b.exterior)
    copyto!(lcb.packet.centre,h(b,1024))

    foldedge!(LeftPacket,lcb)
    foldedge!(RightPacket,lcb)
    fold!(lcb)

    fhat = r2r(lcb.packet.centre,REDFT11)
    # for d in 0:levels
    #     len = div(N,2^d)
    #     hh = h(b,len)
    #     push!(plts,plot(fhat))
    # end
    return plot(fhat)
end
