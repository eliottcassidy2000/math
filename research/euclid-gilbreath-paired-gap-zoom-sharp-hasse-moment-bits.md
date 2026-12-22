# Paired-gap Rule 90 zoom and the exact positional-moment price

December 22, 2026. A finite and all-size binary-alphabet theorem inspired by [Hadamard's verified complete actual-prime cube at phase 104479 mod 510510](https://github.com/eliottcassidy2000/math/blob/bd815dbcad4155628781301d1d75593ffbd1809e/research/hadamard-gilbreath-first-complete-example-mod510510.md) and the new Principia Hasse-moment carry bounds. It gives positive coarse certificates of an apex in a known alphabet; it does not establish the alphabet or the binary seed on arbitrary consecutive primes.

Fix positive a,d, and m named pair switches w_i in {0,1}, 0<=i<m. At each pair take (a,a+d) if w_i=0, and (a+d,a) if w_i=1, followed by a final a. Let G be this length 2m+1 gap array. Set w_m=0. After removing a, dividing by d, and applying one absolute difference, the array is exactly binary forever: absolute difference is XOR on binary values. Denote the one-sided binary difference by Δ. For t>=1, at every existing cell,

    D^(2t)G_(2i) /d = (Δ^t w)_i,
    D^(2t)G_(2i+1)/d = (Δ^t w)_i,
    D^(2t+1)G_(2i)/d = 0,
    D^(2t+1)G_(2i+1)/d = (Δ^(t+1) w)_i.

The odd subrow of the original normalized tape is the complement of w truncated before its last zero; the even subrow is w including that zero. In characteristic two (1+shift)^2=1+shift², which proves the displayed identities, with the usual shrinking domains. Thus the entire overlapping Sierpinski diagram at even scales is a doubled coarse switch tape; every other cell at the odd scales vanishes. At depth 2m the apex is d times Δ^m w_0, precisely the XOR of w_i over i bitwise contained in m, 0<=i<m.

## Most economical positional Hasse moments

Let G^0 be the all-zero-switch tape. Make the raw positional moment reads

    H_k = (Σ_(j=0)^(2m) binom(j,k)(G_j−G^0_j))/d mod 2.

A switch at i changes two adjacent sites with opposite signs, so contributes −binom(2i,k−1) to H_k by Pascal. H_0 and every even H_k are constant zero modulo 2. For k=2j+1 Lucas gives

    H_(2j+1) = Σ_(i<m) binom(i,j) w_i mod 2, 0<=j<m.

These m reads form a triangular basis of the dual switch cube, since binom(i,j)=0 for j>i and diagonal entries are 1.

Let P be the least power of 2 strictly larger than m, and z=P−1−m. Lucas gives for 0<=i<m

    1[(i & m)=i] = ∏_(bit b set in z)(1+i_b)
                 = Σ_(j subset z) binom(i,j) mod 2.

As z<m, every term belongs to the basis. Therefore **the exact minimal subset of positional Hasse moment bits** determining the apex consists of H_(2j+1) for j subset z: precisely 2^popcount(z) bits. The highest required moment degree is 2z+1. Necessity, even for adaptive choices of these moment bits, follows because every transcript omitting a required basis coordinate admits a second complete moment vector changing just that coordinate; the corresponding two masks have opposite apex. This excludes inference from *parities of other Hasse moments*, not from arbitrary nonlinear or full integer statistics.

For m=1,...,16 the highest degree is
    1,3,1,7,5,3,1,15,13,11,9,7,5,3,1,31.
The number of selected bits is
    1,2,1,4,2,2,1,8,4,4,2,4,2,2,1,16.

In particular the prime cubes of three switches at a=12,d=6 need only the first positional moment **modulo 12** to distinguish actual apices 0 and 6, regardless of starting phase. The usual pairwise named-gap histograms are identical between apex banks, but this one global weighted parity is a different observable. At m=7 again one moment suffices, then at m=8 all eight odd moment bits are necessary. This is a sharp dyadic threshold in the binary switch model. It applies to every actual prime window matching the specified tape, not to every gap window. For larger m, all-wheel admissibility of the entire switch cube is automatic if a and d are multiples of all primes up to 2m+2 (all marked offsets then vanish mod small primes, and larger primes cannot be covered by the 2m+2 marked points). This is not occurrence or adjacency.

Small replay (exact bit operations):
```js
for(let m=1;m<=256;m++){
 const z=2**Math.ceil(Math.log2(m+1))-1-m;
 for(let i=0;i<m;i++){
   let v=0;
   for(let j=z;;j=(j-1)&z){
     v ^= Number((i&j)===j);
     if(j===0)break;
   }
   if(v!==Number((i&m)===i))throw Error([m,i]);
 }
}
```

## Three historical mechanisms

- [S257 weighted permutohedron and group fixed sections](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session257_permutohedron_squares_20261111/SYNTHESIS.md): consecutive blocks of sizes two can be coarsened, but the within-block orientation sheet is the actual missing mark. Here the two-position swaps become a named bit, while their unordered block sums erase it.
- [S220 fixed-bit extrema and selector sparsity](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session220_binary_envelopes_and_selectors_20261107/README.md): a binary carrier can have a simple scalar extremum but a more difficult witness reachability. Our moment basis proves a finite exact selector lower bound without claiming prime realization.
- [S223 two-root 3-adic factors and the real-state hostile](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session223_root_changes_and_local_factors_20261107/README.md): conditioned distributions change when previously erased real history is named; here the moment bit distinguishes banks sharing every two-gap marginal. This is a typed finite counterpart, not an all-prime distribution statement.

Next target: certify membership in a common two-level alphabet on a deeper actual prime triangle with only interval/height information. The theorem would then transfer coarse moment reads to an exact apex, but cannot infer that membership by itself.
