# Signed affine lifts and a failure of modular connectivity

This extends [the square-sum and Collatz table comparison](SQUARE-SUM-COLLATZ-TABLES.md). The affine lifts below do not use Collatz halving.

## Exact recursive copies for every odd base

Fix odd q≥3. Let G_q have the positive integers as vertices and the edges x+y=q^k. Put σ(x)=1 on odds and −1 on evens. Use
F_d(x)=qx+dσ(x),   −(q−1)/2≤d≤(q−1)/2.
For each x the images run through the centered q-block around qx, so the images partition the integers starting at (q+1)/2. Every edge has opposite-parity endpoints, so its offsets cancel within a copy and the sum label is multiplied by q.

For the converse, if F_d(x)+F_e(y) is a power of q, then dσ(x)+eσ(y) is a multiple of q with absolute value at most q−1, hence zero. If x,y have the same parity then e=−d, so both outputs have the same parity; their sum cannot be a power of odd q. If x,y have opposite parity then e=d and the output label is q(x+y). Thus there are no edges between copies and each is induced. At depth b the union of all word images is exactly the tail starting at (q^b+1)/2. This is a partition into q^b mutually nonadjacent copies, each itself a forest with multiple connected components. To see the tail formula, the outermost images of the next least parent x start at qx−(q−1)/2.

At q=3 the three maps are 3x and the two parity-signed numerators 3x±σ(x): each individual rail gets a raw 3x±1, but edges have opposite rails and offsets cancel. At q=9 the labels 9^k are actual squares and one stage can equivalently be taken as two q=3 stages. In fact the two-stage offsets are 3d+(-1)^d e for d,e in {-1,0,1}, giving each offset −4 through 4 exactly once.

## What every multiplication table misses

A positive vertex v has a descending edge exactly when there is a power of q strictly between v and 2v. There is never more than one. The roots are the intervals [q^j,(q^(j+1)−1)/2]. Every vertex descends to its unique root (adjacent vertices have the same descending root), so 1 and q are in different components. At N=q^k−1 the exact root count is (q−2)(q^k−1)/(2(q−1))+k/2, by summing interval lengths.

On Z/m, with no positivity restriction, translations by shell differences generate exactly the multiples of g=gcd(m,q−1): every difference is a multiple of q−1, and q²−q has gcd with m that need not equal g, but a sufficiently high power can be avoided by using the residue reflection r_1 when the label 1 is included. **For the actual shell convention k≥1, use the following more precise formulation.** The differences generate multiples of h=gcd(m,q(q−1)), because q²−q is a difference and divides all others. More explicitly, for the nondegenerate shell convention the same proof applies directly with h. Components correspond to orbits of r↦q−r modulo h. Including the degenerate shell 1 (which contributes no positive edge) instead gives g and r↦1−r. This distinction matters if the modulus shares a factor with the base.

For q=9 the pair 1 and 9 are joined modulo every m *if the degenerate shell 1 is included*. Without that convention they are distinguished already modulo 3. A witness that works in the nondegenerate convention is **1 and 145**. The latter is in the root interval [81,364] and 145−1=144 is a multiple of 72=q(q−1). Therefore they are joined modulo every m using just the ordinary shells 9 and 81. More generally, take any two distinct roots in the same class modulo q(q−1); since root intervals have unbounded length, such pairs occur infinitely often.

## Restoring the missing square shells

With all odd square labels, the positive graph has exactly four components: the pairs of residues x and 1−x modulo 8. Every edge respects these pairs. To move from x to x+8, choose three sufficiently large consecutive odd roots, with squares s0,s1,s2. The four reflections in order s1,s2,s1,s0 move first by s2−s1 and then by s0−s1; the combined increment is 8. For large enough roots all intermediates are positive, since the gaps grow linearly while the squared labels grow quadratically. A sufficiently large odd square reflection connects the two rails in each pair. Adding all even squares joins the four components: an even shell congruent to 0 modulo 8 connects r with −r, and together −r and 1−r generate all residues.

For the original vertices 1 and 9, allowing all odd squares gives first connection at cap 41, with path 1–8–41–40–9. At cap 40 the closed component of 1 is {1,8,17,24,25,32}, verified just by listing allowed odd square sums ≤80. Four is also the minimum number of odd-square edges at any cap: parity forces even length, and a two-edge route would need two odd squares differing by 8, namely 1 and 9; it must go through 0. With all squares the cap drops to 14: 1–3–13–12–4–5–11–14–2–7–9. At cap 13 the closed component of 1 is {1,3,4,5,6,8,10,11,12,13}.
