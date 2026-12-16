# Exact testing exponent for alternating Gilbreath wheel gaps

In the [wheel moment law](https://github.com/eliottcassidy2000/math/blob/2a82d5fc4150522263a70477d4266c496455f84b/research/gilbreath-wheel-gap-sampling-exponential-separation.md), U samples admissible gaps uniformly, while J samples admissible gap/start pairs uniformly and forgets the start. Put b=m/log m, Y=log(J/U), and M_s=E_U exp(sY). The proved limit for b^(-1) log M_s is ψ(s)=s log 2−log(1+s), for fixed s>0. In fact
    log(1−TV(U,J))=−(c+o(1))b,
    c=log 2−1−log log 2=0.05966010114...
This gives the exact exponential rate of optimal sampling error (one half the overlap at equal priors), not just an affinity upper bound.

Choose s=1/log 2−1, where ψ'=0. The overlap is E_U min(1,e^Y)≤M_s. For the reverse estimate use the tilted probability law dV=e^(sY)dU/M_s. Fix ε>0 and choose t∈(0,s) small so that ψ(s±t)−ψ(s)<tε/2. Under V, E e^(±tY)=M_(s±t)/M_s, so the moment law and Markov give V(|Y|≥εb)→0 exponentially. On |Y|≤εb the integrand min(1,e^Y)e^(−sY) is at least exp(−εb), since 0<s<1. Thus the overlap is at least M_s exp(−εb)(1−o(1)). Send ε to zero. This is the [Chernoff](https://www.jstor.org/stable/2236576) tilt supplied directly for a changing array of independent, nonidentical prime packets.

The optimal test compares the gap's number of admissible starts with its uniform-gap mean. The decisive tilt is approximately 0.443, not the Hellinger midpoint 1/2. This tests the cost of forgetting the start on the finite wheels, not the distribution of actual prime gaps.
