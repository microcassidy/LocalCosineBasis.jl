"""
Notes:
left: f(-t) = f(t)(1 - g(t)) / g(-t) on [0,a]
    - The outer reversed to account for the filter direction evaulation (during summation)
    - the inner filter needs reversing for the same reason
"""
function foldedge!(::Type{LeftPacket}, lcb::LocalCosineBasis)
    m = lcb.m
	n = length(lcb.packet.centre);
	back  = n:-1:(n-m+1)
	front = 1:m

    for idx in 0:m-1
        sgn = sign(lcb.packet.centre[idx+begin])
        lcb.packet.left[end-idx] = log(abs(lcb.packet.centre[idx+begin]))
        lcb.packet.left[end-idx] += log(1 - lcb.bell.interior[idx+begin])
        lcb.packet.left[end-idx] -= log(lcb.bell.exterior[end-idx])

        lcb.packet.left[end-idx] = exp(lcb.packet.left[end-idx]) * sgn
    end
    nothing
end

"""
right: f(2-t) = -f(t)/g(2-t) * (1 - g(t)) on [1-a, 1]
        - the interior filter needs reversing as it is for the LHS
        - The time reversed exterior filter is the forward filter rev(rev(x)) = x and therefore does not need to be flipped
        - The time reversed exterior filter is the forward filter rev(rev(x)) = x and therefore does not need to be flipped
        - the above also makes sense because the sum is contracting  >---1---< as we are moving from left to right
        - it is accounting for the imaginary rising edge of it's neighbour

        - The entire statement needs reversing as it is for the values of the time reversed component on the exterior
        - If the outer reverse is 'evaluated' it will simplifify to reverse(back) .* (1 .- b.interior) ./ reverse(b.exterior)??
        -an imaginary rising edge of the exterior
"""
function foldedge!(::Type{RightPacket}, lcb::LocalCosineBasis)
    m = lcb.m
	n = length(lcb.packet.centre);
	back  = n:-1:(n-m+1)
	front = 1:m
    mt = max.(lcb.bell.exterior,eps())

    sgn = -sign.(lcb.packet.centre[back])

    for (idx,b) in enumerate(back)
        sgn = - sign(lcb.packet.centre[b])
        lcb.packet.right[idx] = log(abs(lcb.packet.centre[b]))
        lcb.packet.right[idx] += log(1 - lcb.bell.interior[idx])
        lcb.packet.right[idx] -= log(lcb.bell.exterior[end-(idx-1)])
        lcb.packet.right[idx] = sgn * exp(lcb.packet.right[idx])
    end

    nothing
end


function fold!(lcb::LocalCosineBasis)
    m = lcb.m
    for i in 0:m-1
        lcb.packet.centre[begin+i] = sign(lcb.packet.centre[begin+i])*exp(log(lcb.bell.interior[begin+i]) + log(abs(lcb.packet.centre[begin+i])))
        lcb.packet.centre[begin+i] += exp(log(lcb.bell.exterior[end-i]) + log(abs(lcb.packet.left[end-i]))) * sign(lcb.packet.left[end-i])

        lcb.packet.centre[end-m+1+i] = sign(lcb.packet.centre[end-m+1+i]) * exp(log(lcb.bell.interior[end-i]) + log(abs(lcb.packet.centre[end-m+1+i])))

        lcb.packet.centre[end-m+1+i] -= sign(lcb.packet.right[end-i]) * exp(log(lcb.bell.exterior[begin+i]) + log(abs(lcb.packet.right[end-i])))
                                           #reversed as the filter is on the right, the filter doesn't need reversing twice
    end

    nothing
end
