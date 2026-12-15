# Exact factorial decay of the missing pilot information

Use the [optimal r-symbol pilot quantizer for r>=3](https://github.com/eliottcassidy2000/abstract-structures/blob/6e7d4d42e8a4e908e1a4693757a4d273369bb5e7/marked-matching-walk/poisson-pilot-three-or-more-bins-singleton-theorem.md): for Poisson(lambda), 0<lambda<=1, retain exact counts below a=r-1 and pool all counts >=a. Let p_j=e^(-lambda)lambda^j/j!, and let L_a be the weighted residual variance on the pooled tail.

Then, uniformly over 0<lambda<=1,
`L_a = p_(a+1) * [1 + 4lambda/(a+2) - lambda/(a+1) + O(lambda²/a²)]`.
In particular the missing information is asymptotic to **the first probability the bank cannot separate**, namely p_r, not to the whole pooled tail, whose leading probability is p_(r-1).

Proof: shift by a and define M_j=sum_{k>=0} k^j p_(a+k), with 0^0=1. The exact loss is M_2-M_1²/M_0. Write t=lambda/(a+1) and u=lambda/(a+2). By the successive Poisson ratios, M_0=p_a(1+t+O(t²)), M_1=p_(a+1)(1+2u+O(t²)), M_2=p_(a+1)(1+4u+O(t²)). Substitution gives the expansion; the tail bounds are uniform since the ratios decrease with k. The leading difference between the best r- and (r+1)-symbol Gaussian variances is thus also proportional to p_r.

In the critical pilot experiment, the Gaussian variance shortfall from reporting *every* pilot count is (1-lambda)L_a/c² when A/q^(3/2)->c. Since v->v_infinity>0 at any fixed 0<lambda<1 and c>0, the accompanying TV shortfall has the same factorial rate (differentiate 2 Phi(sqrt(v)/2)-1). Consequently the smallest alphabet making that limiting TV shortfall <=epsilon, at a fixed pilot fraction and concentration scale, obeys
`r = (1+o(1))*log(1/epsilon)/log log(1/epsilon)`.
This is a statement about convergence to the all-pilot-count read, not the full raw-label experiment, and takes q->infinity for each fixed alphabet before sending epsilon to zero.
