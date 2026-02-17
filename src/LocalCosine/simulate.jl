"""
   Generates NR locally stationary process realizations
    by filtering a white noise (z) through a slowly varying filter (kernel);
   The filtering is done by convolution in the time-domain.

 Inputs
	NR  : number of realizations
       N   : size of signal

 Outputs
  	x   : N*NR matrix containing NR realizations of a
             locally stationary process
"""
function make_process(nrealisations::Int,N::Int)
    h = ones(10)/10
    ξ(p,k) = π(k + 1/2)/lₚ
    2
end
