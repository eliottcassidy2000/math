# Arbitrary overlap banks reach full noisy distance by 2b−2

Let S be a finite set of positive lengths with gcd(S)=1, b=max S and d=|S|. On a length-L tape the full bank reads all intervals of each allowed length. For b≥2 the Hamming distance of this unrestricted tape code is d at every L≥2b−2. The universal horizon in terms of b alone is **sharp**: S={b−1,b} attains it. No reflection condition on S is needed. Combined with [Shannon's endpoint obstruction and symmetric equality](https://github.com/eliottcassidy2000/math/blob/bff3e6953eefcfcf1c9ea9f6021a2f01e1066a23/research/shannon-gilbreath-reflection-symmetric-overlap-noisy-horizon.md), the first full-distance length lies between min S+b−1 and 2b−2.

## Underpriced cuts must be periodic

Encode a tape by prefix heights on 0,…,L, so one interval read is one edge-difference on the graph with edges i↔i+s. The Hamming distance is the minimum cut: any nonconstant difference of prefix-height assignments has a nontrivial threshold cut contained in the changed edges, and an indicator height difference realizes the cut. One can shift the potential to make its height at zero vanish. Adding a sufficiently positive common tape also realizes it in the positive unbounded integer tape model.

If a cut has fewer than d edges, some length s∈S has *no* crossing. All chains of step s are present, so the binary cut colors are periodic mod s. The coloring on Z/s has a least cyclic period g|s, with 2≤g≤s for a proper nontrivial cut and L≥b. For each t∈S with g not dividing t, a full cycle of g start sites contributes at least two t-edges across the cut: rotation by t changes the coloring somewhere, and the two mismatch directions have equal counts. If g divides t, it contributes none. Let u be the number of allowed lengths not divisible by g; gcd(S)=1 gives u≥1. The number of zero lengths is at most floor(b/g).

At L≥2b−2, any t≤b−1 has at least b available start sites. For t=b that is not divisible by g, there are at least b−1≥g floor(b/g) sites. Therefore every one of the u nonzero lengths contributes at least 2 floor(b/g) crossings. Their total is at least
```
2u floor(b/g) ≥ u + floor(b/g) ≥ d,
```
a contradiction. The end vertex has degree d, so equality holds. The case b=1 has horizon L=1. For S={b−1,b}, the endpoint obstruction gives L≥2b−2, proving sharpness.

## Exact algorithm below the universal horizon

For b≤L<2b−2, form a weighted residue graph R_s for every s∈S with s≥2 by contracting the step-s chains. Add one unit to the weight between residues i mod s and (i+t) mod s for every start 0≤i≤L−t and t∈S, ignoring loops. The quotient has s vertices; parallel observations remain separate. Then
```
distance(L,S) = min(d, min_(s∈S, s≥2) edge_connectivity(R_s)).
```
Use zero for a disconnected quotient and +infinity for an empty inner minimum. Every residue cut lifts with the same cost, and any cut below d is constant on one complete step-s chain family by pigeonhole. This computes the exact non-symmetric horizon with no search over colorings and gives a residue-period witness whenever a bank is short. After L≥b a new vertex attaches by d edges, so once the target is met it cannot be lost. For example S={1,4,5} first reaches d at L=7, not min S+b−1=5.

These are finite readout guarantees, not prime-adjacency certificates and not a leading-prime wall theorem.

## Only one bank is worst at a fixed maximum

For b≥3, **every gcd-one bank other than {b−1,b} already has full distance at L=2b−3**. In the periodic-cut proof let h=floor(b/g). A nonzero class t≤b−1 has at least b−1 starts and thus at least hg starts: if b is divisible by g, the only way to have fewer than b starts here is t=b−1, in which case it has hg−1 starts instead. For t=b, a nonzero class also has at least hg starts except if b≡1 mod g, when it has exactly hg−1. These two exceptions are mutually exclusive. Thus at most one nonzero length loses at most one crossing compared with h complete start cycles. Summing gives at least 2uh−1 crossings. This is ≥u+h≥d for positive u,h except u=h=1. In that last case d≤2, and the only potentially deficient length is one of the two exceptions just described. If b≡0 mod g and h=1 then g=b, so a zero length must be b and the only exceptional nonzero is b−1. If b≡1 mod g and h=1 then g=b−1; a zero length must be g and the exceptional nonzero is b. Both give exactly {b−1,b}. This isolates the sole worst bank, not just a sharp example.
