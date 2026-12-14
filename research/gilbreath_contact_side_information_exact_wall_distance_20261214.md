# Exact error and erasure distance when Gilbreath contacts are known

This reverses the observer in the [atlas's shared marked-K4 read budget](https://github.com/eliottcassidy2000/abstract-structures/blob/baa0c7d749ab28d4b5ea8ede8b407511f7632799/abstract-concepts/gilbreath-marked-k4-joint-contact-read-budget.md): rather than reading all essential wall flags to get the contact window, take that window as side information and ask which faulty wall reads it can repair. The neighboring [two-digit placement calculation](https://github.com/eliottcassidy2000/math/blob/7994d8a55111495601e09de9c58b7dbe3a1be0e5/research/gilbreath_two_digit_width_optimal_placed_contacts_20261214.md) uses the support as a sumset. Here the same support is a parity-check matrix whose kernel keeps the dyadic carry.

## Statement

Use the same cap-two, odd-reset model inside an unpadded zero block. Let L=r+s with s≥1. Assume the s consecutive exact contact bits and one noisy read of each of the L wall flags are supplied. With at most t wrong flags and e erasures at known positions, recovery of the whole wall is possible in all cases iff **2t+e < D(r,L)**, where D is given by:

- If r is a power of two, D(r,L)=floor(L/r).
- Otherwise put h=2^floor(log₂ r), L=2hc+b, 0≤b<2h. Then
  D(r,L) = min(floor(L/h), D(r−h, ch+max(0,b−h))).

For the recurrence at intermediate lengths, D is allowed to be zero. The actual distance for L≥r is positive. For width 7 the distances at lengths 12, 15, 23 are 2, 3, 5, respectively. In particular seven-bit-wide decoding from eight exact contacts and fifteen noisy wall flags can correct one wrong flag, or two erasures, uniformly, but not one of each.

## Proof

A contact window is the vector of the s successive outputs of Δ^r, where Δ=1+shift over F₂: Lucas's submask stencil is exactly the coefficient row. Walls with the same contacts form an affine translate of C(r,L)=ker Δ^r on the window. The order-r recurrence has first and last coefficient 1, so the first r bits can be chosen freely and extend uniquely to an infinite binary word with Δ^r=0. The words binom(j,i) mod 2, 0≤i<r, form a basis: Δ lowers i by one and their evaluations on 0,…,r−1 are triangular with unit diagonal. Thus D(r,L) is the least prefix weight of a nonzero infinite word of this form, and this definition applies even for L<r.

If r is a power of two, Δ^r=1+shift^r: a word is r-periodic and one bit on a least-observed lane gives floor(L/r). Otherwise choose h as above. All basis words are periodic with period 2h. Write their two h-site blocks as (u,u+v): for i<h the i-th basis digit is the same on the two blocks, while for i=h+k it vanishes on the first and equals binom(j,k) on the second. Consequently u is arbitrary and v is an arbitrary order-(r−h) word on h sites.

If v=0, a nonzero u can put a single one on the least-observed pair, for cost floor(L/h). If v≠0, for each v_j=1 choose u_j to put the one on the less observed position of the pair, and put zero on both when v_j=0. Each pair incurs c times v_j, with one added exactly when both positions were observed in the remainder; these are the first max(0,b−h) indices. Since v has period dividing h, this is exactly its weight on a prefix of length ch+max(0,b−h). Minimizing proves the recurrence.

All distinct walls on the actual window differ by a nonzero codeword, and every such difference is realizable in the model by triangular inversion. After e erasures, distinct walls have Hamming distance at least D−e, so at most t errors cannot make them ambiguous if 2t+e<D. Conversely take a minimum-distance pair, erase as many of the differing sites as allowed, and split any remaining discrepancies between two possible error patterns. This produces one readout compatible with both walls when 2t+e≥D.

For non-dyadic r, each nonzero v has even weight per h block because r−h<h and each basis word used there has even weight on that block. Thus the distance is always either 2 floor(L/(2h)) or that number plus one. The recurrence decides the finite-tail bit exactly. As another consequence, any clean consecutive r-site wall segment suffices to recover the whole window given the exact contacts, by running the order-r recurrence in both directions. This breaks if the contacts themselves are noisy; it does not establish a cap or any prime-gap claim.

## Exhaustive small replay

```js
function distance(r,L){
 if((r & (r-1))===0)return Math.floor(L/r);
 const h=2**Math.floor(Math.log2(r));
 return Math.min(Math.floor(L/h), distance(r-h,
  Math.floor(L/(2*h))*h+Math.max(0,L%(2*h)-h)));
}
function brute(r,L){
 let best=Infinity;
 for(let mask=1;mask<(1<<r);mask++){
  let wt=0;
  for(let j=0;j<L;j++){
   let b=0;
   for(let i=0;i<r;i++)if(((i&j)===i)&&(mask>>i&1))b^=1;
   wt+=b;
  }
  best=Math.min(best,wt);
 }
 return best;
}
let n=0;for(let r=1;r<=11;r++)for(let L=0;L<=56;L++){
 if(brute(r,L)!==distance(r,L))throw Error([r,L]);n++;
}
if(distance(7,12)!==2||distance(7,15)!==3||distance(7,23)!==5||n!==627)throw Error("fixture");
console.log({n, examples:[12,15,23].map(L=>[L,distance(7,L)])});
```
