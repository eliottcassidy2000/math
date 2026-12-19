# Explicit cooling constants at positive power-of-two depth limits

In the [iid biased packet classification](https://github.com/eliottcassidy2000/math/blob/e2352e09efb92b1661945f5d2d75173bd2156376/research/gauss-gilbreath-complete-biased-cooling-packet-limits.md), take the ordinary positive 2-adic limit d=2^a. Write h for the high-block Bernoulli parameter, and q∈(0,1) for the geometric continuation probability used there. The positive-depth packet has a closed cooling formula: define A_j=h^(j+1)+(1−h)^(j+1). Its probability of all zeros at length J=kd+r, 0≤r<d, is

    p_J = A_k^(d−r) A_(k+1)^r.

Indeed (1+X)^d=1+X^d in F₂. Each output tests equality of two input labels at distance d; the J constraints are a forest of paths on residue classes mod d, with d−r paths of k edges and r paths of k+1 edges, including the isolated vertices if k=0. Each connected component must carry one constant bit. Multiplication of those independent component probabilities gives the formula. This is a case where contracting the named equalities before taking a probability retains the overlap exactly.

With the convention p₀=1, the generating function and hot probability are

    S(q)=Σ_(k≥0) q^(kd) Σ_(r=0)^(d−1) q^r A_k^(d−r)A_(k+1)^r,
    H_*=1−(1−q)(S(q)−1)/q.

In particular S is rational. For j=0,…,d write u=h, v=1−h. Taking coefficients in an auxiliary t,
    
    S(q) = Σ_(j=0)^d  (u^j v^(d−j)) / [1−q^d u^j v^(d−j)]
                         · [t^j] Σ_(r=0)^(d−1) q^r (1+t)^(d−r)(v+ut)^r.

Expand each A factor and sum the now-geometric k terms to prove this identity. For d=1, it reduces to S(q)=u/(1−qu)+v/(1−qv). There is also an exact monotone comparison for every packet length: increasing d through powers of two cannot increase p_J. More generally splitting any path of a edges and b edges into two paths, with a,b≥1, replaces A_(a+b) by A_a A_b≤A_(a+b). This follows from positive correlation of the two equality events that share their middle bit, or directly by subtracting to get uv(u^a−v^a)(u^b−v^b)≥0. The comparison for the balanced chain lengths follows from convexity as shown below. For h≠1/2 and 0<h<1, once d≥J the value reaches A_1^J (disjoint pairs).

For the monotone comparison, distribute J edges as evenly as possible among d chains, with zero-length chains allowed. The sequence log A_j is convex because A_j is the sum of two geometric sequences. Moving one edge from a chain of length a to another of length b with a≥b+2 cannot increase the log product. Add an empty chain and rebalance; this proves monotonicity even for arbitrary d in the abstract chain formula. In the iid cooling model this gives the reversed monotonicity for H_* at the positive dyadic limits, with the same supplied h. No approximation to prime gaps is assumed.