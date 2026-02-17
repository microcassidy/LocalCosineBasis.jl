function unfoldedge!(::Type{LeftPacket}, lcb::LocalCosineBasis)
	m = lcb.m
	front = 1:m

	for idx in front
		sgn = sign(lcb.packet.centre[idx])
		lcb.packet.left[idx] = log(abs(lcb.packet.centre[idx]))
		lcb.packet.left[idx] += log(1 - lcb.bell.interior[idx])
		lcb.packet.left[idx] -= log(lcb.bell.interior[idx])
		lcb.packet.left[idx] = sgn * exp(lcb.packet.left[idx])
	end
end
function unfoldedge!(::Type{RightPacket}, lcb::LocalCosineBasis)
	m = lcb.m
	n = length(lcb.packet.centre)
	back  = lastindex(lcb.packet.centre):-1:lastindex(lcb.packet.centre)-m+1
	front = 1:m
	lcb.packet.right[front] = sign.(lcb.packet.centre[back]) .* exp.(log.(abs.(lcb.packet.centre[back])) + log.(1 .- lcb.bell.interior) - log.(lcb.bell.interior))
	nothing
end

function unfold!(lcb::LocalCosineBasis)
	m = lcb.m
	n = length(lcb.packet.centre)
	lcb.packet.right .= 0
	lcb.packet.left .= 0
	back  = n:-1:(n-m+1)
	front = 1:m

	lcb.packet.left = sign.(lcb.packet.centre[front]) .* exp.(log.(lcb.bell.exterior[reverse(front)]) + log.(abs.(lcb.packet.centre[front])))

	lcb.packet.right= -sign.(lcb.packet.centre[back]).* exp.(log.(lcb.bell.exterior[reverse(front)]) + log.(abs.(lcb.packet.centre[back])))

	lcb.packet.centre[front] =  exp.(log.(lcb.bell.interior) + log.(abs.(lcb.packet.centre[front]))) .* sign.(lcb.packet.centre[front])

	lcb.packet.centre[back]  =  exp.(log.(lcb.bell.interior) + log.(abs.(lcb.packet.centre[back]))) .* sign.(lcb.packet.centre[back])

end
