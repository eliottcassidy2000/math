# Exact abundance and phase bounds for weighted Erdős–Straus ports

The [square-weighted budget](https://github.com/eliottcassidy2000/math/commit/05f688888472a07b4fe9b61f1eaf9b8679d15cfa) forces one opposite pair at its threshold. Here is the exact least **number of opposite residue pairs** at every weight, and a sharp phase bound for the other exit even when the box does not admit a short-arc description.

Let \(q=2r+1\) be prime with \(r\) an odd prime, let \(D\) be a divisor residue set in \(\mathbb F_q^\times\), and omit the factors with residue 1. Count \(n\) nonsquare copies other than \(-1\) and \(m\) nonidentity square copies. If there is no \(-1\) copy, assume \(n>0\) and put \(W=n+2m\). Then the minimum number of **unordered** pairs \(\{a,-a\}\subset D\), over all these residue-copy configurations, is
\[
\max(0,\min(r,W+1-r)).
\]
If a \(-1\) copy occurs, the corresponding minimum is \(\min(r,n+m+1)\), regardless of further \(-1\) copies. All-square boxes without \(-1\) have no such pairs.

For the translated exit, suppose the box contains a nonsquare but no opposite pair; then \(W\le r-1\). Among the \(r\) candidate phases \(t=\log_a p\) of the necessary parity \(t\equiv n\pmod2\), **at most \(r-W\) phases** can also miss the translated exit \(-p\in D/D\), for any primitive root \(a\). The bound is exact on the same elementary extremizers. This is a bound on hypothetical phases for a fixed divisor set, not a prime distribution theorem: on a given Erdős–Straus row \(p\equiv4x\pmod q\) already fixes the tested phase.

## Proof: grow both halves, including after the first hit

Use exponents in \(C_{2r}\), writing \(A,B\) for the even and odd layers. First apply the \(n\) odd steps. Each is a generator: a nonempty subset invariant under it would be full. Thus the total size is at least \(\min(2r,n+1)\). Each new odd step exchanges the two parity coordinates, so **both** new layers are at least as large as the previously larger one. Consequently after \(n\) odd steps both layers have size at least \(\min(r,\lceil n/2\rceil)\); for even \(n<2r\) one has at least \(n/2+1\). The next \(m\) steps are square generators of their order-\(r\) subgroup. Each grows each layer by one until that layer is full. Combining the bounds, independent of whether an opposition has already appeared, gives
\[
|D|\ge \min(2r,W+1).
\]
The \(r\) antipodal bins have capacity two. Hence at least \(\max(0,|D|-r)\) bins are double. This is sharp: use \(n\) copies of exponent 1 and \(m\) copies of exponent 2. Since \(n\ge1\), the integer subset sums fill \([0,W]\) and realize the count exactly, including saturation.

With a \(-1\) copy, the divisor set is invariant under the antipodal shift. Quotient by it, obtaining \(C_r\), where each of the remaining \(n+m\) active copies is a generator. Each increases the occupied-bin count by one until all \(r\) bins are occupied, and **every** occupied bin gives an opposite pair. Take the odd copies of exponent 1 and the square copies of exponent \(r+1\), which are the same step in this quotient, for equality.

## Proof: how many translated phases can still fail?

The [fixed-row factorization](https://github.com/eliottcassidy2000/math/commit/9d1faba6ab707169931cfb3619736803634d3efb) gives the second target \(r+t\) in exponent coordinates, with \(t=\log_a p\). Since \(p\equiv4x\pmod q\), \(t\) has parity \(n\). The two halves are now read as subsets of \(C_r\), with a fixed offset for the odd half.

- For even \(n\), \(r+t\) is odd. One cross-difference, from \(A\) to \(B\), already covers at least \(|A|+|B|-1\ge W\) of the \(r\) possible odd targets by Cauchy–Davenport (the prime-order case of [Kneser's inequality](https://arxiv.org/abs/1303.3539); truncate at \(r\)).
- For odd \(n\), \(r+t\) is even. Either half has at least \((W+1)/2\) points, so its self-difference already covers at least \(W\) of the \(r\) possible even targets.

For the interval extremizer, \(D-D=[-W,W]\). In the allowable target parity this covers exactly \(W\) positions, since \(W\equiv n\pmod2\). Thus exactly \(r-W\) can be missed. Unlike the formula for a filled short arc, this is a worst-case bound over arbitrary boxes of the stated weight. It needs no near-critical condition or inverse classification. Neither result counts distinct integer decompositions: several residue pairs can use the same canceled divisor ratio. Neither forces a suitable row for every prime of Erdős–Straus.

## Replay

The [standalone replay](https://github.com/eliottcassidy2000/math/blob/1db616d4a0b9ec7b3466205d8e1fb81ab08c72ee/04-computation/erdos_straus_weighted_opposite_supersaturation.js) checks 299,240 inverse-class multisets at half-orders 3, 5 and 11 up to weight \(r+3\) (with at most one involution, since further copies have no effect). It tests the extremal constructions through saturation. Inverse flips translate \(D\), preserving opposition counts and difference sets.
