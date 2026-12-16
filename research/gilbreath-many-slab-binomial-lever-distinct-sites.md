# A q+1-slab lever pays at scale D^q without repeated sites

The [two-slab cubic sharp constant](https://github.com/eliottcassidy2000/math/blob/7abedf391535529f44442a95491a3dfb90b1700a/research/gilbreath-two-slab-cubic-sharp-leading-interval.md) uses a large separation and one local correction bank. With q+1 slabs one can build a different, higher-power lever while keeping distinct sites. Fix moment grade r and 1≤q<r. Put q+1 disjoint length-L slabs at positions 0,D,…,qD with D≥L. There exist exact sign banks with every slab quota fixed and all joint grades below r fixed, giving an arithmetic progression of span Θ_(r,q)(D^q L^(r−q+1)). A disjoint local bank fills its entire pitch if D^q≤c_(r,q)L^(r+1).

The subtlety is that the ordinary q-th finite difference at lags all equal to D has repeated middle slots (e.g. coefficient −2 at the middle of a three-slab switch). Instead put w=floor(L/2^q) and use the q lags
```
D, D+w, D+2w, …, D+2^(q−2)w.
```
For q=1 the list just contains D. Multiply an order-(r−q) local switch G, supported in [0,w−1], by the product of W^lag−1 over this list. Every copy of G lands in a slab indexed by the subset's cardinality. Within any one slab, distinct subsets have distinct offsets: the positive binary offsets identify every index except the zero-offset lag, which is then identified by cardinality. The copies within a slab are therefore in disjoint windows of length w. All fit within L/2+O(1), leaving a disjoint local reserve. The sign of each copy is ±1 and each copy separately preserves its own quota because r−q≥1.

The physical switch vanishes through grade r−1. Its grade-r response is the grade-(r−q) response of G times the product P of the q lags, with P=Θ_q(D^q). Use the [complete fixed-grade local bank](https://github.com/eliottcassidy2000/math/blob/3aca9648de0b7f5b54403010905b2369c4df416c/research/gilbreath-two-slab-all-degree-capacity-and-disjoint-pitch.md) inside the length-w window. This gives every multiple of P up to P·Θ_r(w^(r−q+1)), even after activating distinct local switches. A grade-r bank in the unused half of one slab fills all residues provided its capacity is at least P−1. This gives the stated contiguous span.

In particular, three slabs and r=4 give Θ(D²L³) with each slab's first moment fixed separately; the lags D,D+w make the two middle copies disjoint. This is a constructive subbank, not a claim of a best possible fractional constant or realized signs on consecutive primes.
