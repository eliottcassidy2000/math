# Erdős #25: bounded exponent crossing allows depth-free tail covers

This extends the [synchronized depth-free cover](https://app.slack.com/archives/C0CR5PHT4LR/p1796916345270719) and its [maximal-face charging correction](https://app.slack.com/archives/C0CR5PHT4LR/p1796916364617799) to genuine incomparable exponent vectors. It also differs from [uniform compatible-gcd lists](https://github.com/eliottcassidy2000/math/commit/115de6137d0c8eb3b7a620fa85f940ea8f91827e): a packet can have infinitely many different compatible gcd values. As a density result we assume the Haar limsup is null. This is a sufficient case of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), not a solution of the general problem.

A packet is the class \([a_i]_{m_i}\) in the profinite integers, activated on integers \(n\ge m_i\). Assume every modulus has at most \(r\) distinct prime factors. Assume some \(W\ge0\) has the following property for every pair of moduli. On the shared prime support, for their vectors \(u,v\) of positive exponents,
\[
             u\le v+W\mathbf 1 \quad\text{or}\quad v\le u+W\mathbf 1.
\]
The orientation may change from pair to pair; the property is imposed on moduli even if their residue classes are incompatible. No exponent itself is bounded. Under these hypotheses every finite packet union of Haar mass \(\beta\) admits a cover by containing divisor faces of total cost at most
\[
              C_{r,W}\beta,\qquad
              C_{r,W}=2^{r+1}(W+2)^r(2W+1)^r.
\]
A face covers a packet only by containment and with face modulus dividing the packet modulus. Thus if almost every Haar point belongs to only finitely many packets, activated union density exists and equals its Haar measure (equivalently for avoidance).

## The weighted packing only needs short truncations

For each packet make a list of nominated faces: choose any subset of its prime support and on each retained prime drop at most \(W\) exponent steps, never reducing a retained exponent below 1. Include the empty face. There are at most \(J=(W+2)^r\) nominations per packet. For the finite system take the union of nominated faces, and put a capacity \(\mu(F)\) on the weight of **all** packets contained in \(F\), not just those that nominated \(F\).

Choose nonnegative weights \(y_i\) maximizing \(Y=\sum_i y_i\) subject to these capacities. The finite feasible region is compact since each packet nominates itself; at optimum each packet lies in a saturated face, or its weight could increase. Put \(Z=\sum_i m_i y_i1_{[a_i]_{m_i}}\). Then \(\mathbb E Z=Y\). For a compatible pair, the second-moment contribution is \(y_i y_j\gcd(m_i,m_j)\). On the shared coordinates the coordinatewise minimum is obtained by at most \(W\) drops from one of the two packets, by the hypothesis. Thus its entire shared residue face \(F\) was nominated by that packet. Charge this contribution to such a packet and face. For a fixed packet \(i\) and nominated \(F\), the weighted sum over all partners is at most \(y_i\,\mu(F)^{-1}\sum_{j:\,C_j\subseteq F}y_j\le y_i\). Allowing two orders in the pair sum gives \(\mathbb E Z^2\le2JY\). Since \(Z\) is supported in the union, Cauchy--Schwarz gives \(Y\le2J\beta\).

## Maximal saturated faces have bounded overlap, not necessarily disjointness

Keep only maximal saturated faces separately at each prime support. They cover all saturated faces and hence all packets. Two such faces at the same support have exponent vectors each obtained by dropping at most \(W\) from some original modulus. On that support the pairwise hypothesis consequently holds with \(2W\) in place of \(W\). At any fixed Haar point, color these maximal faces by their vector of exponents modulo \(2W+1\). Two of the same color must be coordinatewise comparable: if not, each has an excess of at least \(2W+1\) over the other in one coordinate, contrary to the \(2W\) condition. Since the cylinders share the given point, comparable exponents would make one face contain the other, impossible for two distinct retained maxima. Thus at most \((2W+1)^r\) retained faces of any one support meet a point.

A packet can lie in faces at at most \(2^r\) different supports. Sum the saturation equalities for all retained faces, charging each packet at most \(2^r(2W+1)^r\) times by the preceding overlap bound. The claimed total cost follows from the bound on \(Y\). For \(W=0\) the retained faces at each support are disjoint, as in the synchronized argument.

Each active hit in a covered packet is a delayed hit in its divisor face. Up to \(X\), a delayed class modulo \(d\) has at most \(X/d\) hits. For a tail, apply the finite cover only to the finitely many packets with \(m_i\le X\); their Haar union mass is at most that of the full tail. Hence the normalized upper count of activated tail hits is at most \(C_{r,W}\) times the full tail Haar-union mass, uniformly in \(X\). The latter tends to zero under the null-limsup hypothesis. Finite periodic approximation proves the natural-density assertion.

## A strict example

For each \(e\ge1\), take finitely many distinct new private primes on each of the two packet shapes with moduli \(2^{e+1}3^e q\) and \(2^e3^{e+1}q\). Use zero residues, and use no private prime twice. Shared exponent vectors satisfy the condition with \(W=1\), but at each stage the two shapes are incomparable. Every late activation has deep divisibility at both 2 and 3, so the Haar limsup is null. By taking sufficiently many private primes at each finite stage, their reciprocal packet masses can sum to at least 1 per stage, using the divergent sum of prime reciprocals. Hence the reciprocal-modulus sum can diverge. A deep packet also has arbitrarily many different compatible gcd values from earlier stages. The theorem does not require either of those two simpler hypotheses.
