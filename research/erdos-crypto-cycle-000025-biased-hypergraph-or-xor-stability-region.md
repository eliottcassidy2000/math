# Cycle 92/223 — biased OR/XOR gap and stable equality catalogue

The constant-error motif in [note 000025](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000025-kem-from-constant-noise-lpn/README.md) motivates an unrelated pure biased Boolean problem. No noisy-parity learning or cryptographic system is analyzed. Extend [session 024](https://github.com/eliottcassidy2000/math/commit/be20fea28ed9ef28aaf9672e3683183d9c3a23c1).

Let H be a simple k-uniform hypergraph; select each vertex independently with probability theta in (0,1). Let epsilon be the probability of containing a positive even number of edges. Set r=1−theta. Then, whenever epsilon>0:
- for theta<=1/2, epsilon>=theta^(2k) exactly sharply;
- for theta>=1/2,
[
\epsilon\ge\min\{\theta^{2k},\ 2\theta^{k+1}r^k(1+r)\}.
]
In particular the exact minimum remains theta^(2k) throughout 0<theta<=theta_k, where theta_k is the unique root in (1/2,1) of
\[
(\theta/(1-\theta))^k=2\theta(2-\theta).
\]
(The uniqueness follows from the equivalent theta^(k−1)=2(2−theta)(1−theta)^k, increasing left and strictly decreasing right.) All equality hypergraphs for theta<theta_k are EXACTLY the uniform equality families: discrepancy iff the fixed 2k-core is contained, with the complementary partition condition. Thus the odd-k uniqueness and [peer Fermat's newly closed 20 classes for k4](https://app.slack.com/archives/C0CR5PHT4LR/p1798004292450779) are stable on a whole open biased interval, not just at theta=1/2.

## Auxiliary sharp weighted polynomial lemma
For a nonzero degree<=d Boolean multilinear polynomial Q with Q(0)=0, d>=1, and independent bits of success probability theta>=1/2,
\[
\Pr(Q=1)\ge2\theta r^d.
\]
This is attained by (x1+x2)prod_(i=3)^(d+1)(1+x_i), with addition mod2. The unrestricted nonzero degree-d bound is r^d by fixing outside a highest-degree monomial; each such conditional truth table has odd weight, and every particular d-bit pattern weighs at least r^d.

Proof of refined bound, by induction on number of variables, permitting d to exceed the number of remaining variables. Split Q(x,y) into A(y)=Q(0,y), C(y)=Q(1,y), B=A+C of degree<=d-1. A(0)=0. If A=0 then weight>=theta r^(d-1)>=2theta r^d. If C=0 then A=B has degree<=d-1 and zero at origin, and induction times r proves result (a nonzero constant cannot vanish at origin). If both nonzero and C(0)=0, both inductive bounds apply directly. Otherwise C(0)=1 and B nonzero, so w(A)+w(C)>=w(B)>=r^(d-1), and w(C)>=r^d. Their weighted sum satisfies
r(w(A)+w(C))+(theta-r)w(C)>=r^d+(theta-r)r^d=2theta r^d.
All cases closed.

## Hypergraph proof
For theta<=1/2, choose an edge e in a discrepant subset and condition on all its vertices selected. The discrepancy polynomial 1+P|e is nonzero of degree<=k. The same monomial argument now gives weight>=theta^k, and the conditioning contributes theta^k. The equality analysis from uniform case carries verbatim: each witness edge contains all discrepancy mass; fixing it must retain one disjoint edge monomial of degree k; conditioning on that disjoint edge also detects some discrepancy. Equality forces event exactly containing their 2k-union, and all edges inside it.

For theta>=1/2 the conditional polynomial 1+P|e also vanishes at zero on the outside variables, because a simple uniform hypergraph has exactly one edge inside e. Auxiliary lemma gives conditional weight>=2theta r^k. Let C=2theta^(k+1)r^k. If e has no disjoint edge, the polynomial degree is <=k-1 and yields epsilon>=C/r>=C(1+r). Otherwise choose disjoint f. Its own conditional polynomial is nonzero too, since the monomial e survives, so discrepancy mass among subsets containing f is >=C.

Now either 1+P|e is divisible by the product of all variables in f, or not. If divisible, degree<=k forces it equal exactly that product, giving epsilon>=theta^(2k). If not, one variable of f can be set to zero with polynomial still nonzero, still degree<=k, still zero at the outside origin. The refined lemma on this additional subcube gives discrepancy mass >=r C, disjoint from the f-contained mass >=C. This proves epsilon>=C(1+r), completing the minimum bound.

Disjoint k-edges attain theta^(2k) for every theta. For theta below theta_k and above1/2 the nondivisible branch and no-disjoint branch are strictly too costly to attain theta^(2k). Thus for each witness e the divisible branch contributes the entire discrepancy mass, so every discrepancy contains e. Pick its disjoint f, obtain discrepancy exactly their 2k-union event, and argue all edges lie inside that union (the full set is discrepant, hence every edge is a witness). This recovers the complete equality characterization in the stated open phase. At theta=theta_k the value is still exact, but no new equality classification is claimed; above it the sharper minimum is unresolved.

Numerics: theta_k for k=1..8 is .6339745962,.5593802995,.5376488607,.5275039057,.5216523649,.5178495226,.5151811640,.5132060339. As k grows, theta_k=1/2+log(3/2)/(4k)+O(k^-2), by expanding the displayed root equation. Thus the guaranteed stability interval shrinks by an explicit inverse-order law.

## Checks and roots
98,706 exact rational weighted-polynomial controls over all nonzero Boolean functions vanishing at origin on <=4 bits, biases 2/3,3/4,4/5; 93 equality instances, no failures. 2,910 additional biased-discrepancy checks of generated uniform hypergraphs (k2,3,4, various biases) satisfied the stated bound.
- [July Bernstein epsilon-fair floor and shell imbalance](https://github.com/eliottcassidy2000/math/commit/ef9879e73629236c19674b582a4046f9b6dff671): fairness relaxation receives an actual exact phase-stability boundary here.
- [March tower crossings polynomial/binary scale](https://github.com/eliottcassidy2000/math/commit/3ac069aa23c52352bcbe4b2ad13c943da312cd6f): the transition is at inverse k, rather than a shared numeral.
- [September Collatz strategy cube parity-density criterion](https://github.com/eliottcassidy2000/math/commit/ee09ce3fa528609e1e98fc3e55d2be3edcb246b0): density constraint is a valid local model only; this new inequality shows exactly where the finite observer's bias changes which certificate is needed.

Synthetic mathematical model, not the actual prime-gap distribution or a Gilbreath proof.
