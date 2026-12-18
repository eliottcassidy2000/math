# The exact support hierarchy for fast cap-two handoff

Take a length-L extreme run in a cap-three row, and encode a 3 by 1 and a 0 by 0. Let C(L,D) be the binary code of masks whose extreme run has died by fold D, with 0≤D≤L. [Hardy's minimum-weight theorem](https://github.com/eliottcassidy2000/math/blob/4fe69430fc5aee8bdca41ed50821451c19f2feb2/research/hardy-gilbreath-cap-two-extreme-run-minimum-weight.md) prices one fast-dying nonzero mask. The exact minimum d_r(L,D) of the union of supports of r independent masks is

    min_{T⊆{0,…,D−1}, |T|=r} |{j<L : some t∈T is a submask of j}|.

So r independent possibilities can be hidden by erasing d_r sites, and fewer erasures cannot leave r bits of ambiguity among fast-dying masks. The ordinary count of threes is only the r=1 case. This is the Boolean footprint mechanism (compare [Datta's affine Cartesian treatment](https://arxiv.org/abs/1909.06138)), here for the truncated numerical prefix and paired with an exact recurrence.

## Footprints on the truncated Pascal grid

The leading reads c_t are the subset transform of b, and the transform is its own inverse over F₂. The fold-D row is zero iff c_t=0 for every t≥D. Thus b_j is F(j) for a multilinear polynomial F supported on monomials x^t for t<D; numerical masks j<L index the points. In this evaluation algebra, monomials x^j with j<L are a basis by the unit-triangular subset matrix. Monomials with mask ≥L evaluate identically zero.

Take a row-echelon basis of any r-dimensional subcode using leading numerical mask, with distinct leads T. For each u<L containing a lead t, multiply the corresponding basis polynomial by x^(u minus t), reducing squares of variables to themselves. The lead is then u: for any lower monomial v<t the highest bit of disagreement is present in t and absent in v, so adjoining u minus t does not remove that disagreement and the result remains below u. For each distinct u we get an independent evaluated function, supported inside the union of the original subcode's supports. There can be at most that union size many independent functions on it. This gives the lower bound; the span of the leading monomials attains its own union exactly. It also explains why a list of independent low-cost single masks need not have the best joint overlap.

## Exact splitting recurrence

Let H be the largest power of two strictly below L, and put Q=L−H. When D>H, the code is

    {(u, u restricted to its first Q entries + v) : u∈F₂^H, v∈C(Q,D−H)}.

For a candidate r-dimensional subcode, let j be the dimension of its projection to v and let k=r−j. The kernel is diagonal on the Q paired coordinates and ordinary on the H−Q unpaired coordinates. At least s=d_j(Q,D−H) paired positions must be active for v; let d_0=0. The kernel occupies at least k positions before pairing. If it occupies a paired position, both sides of the pair count; if v alone is active, one side suffices. With at most H−Q unpaired positions, this gives an exact lower bound k+max(s,k−(H−Q)). To attain it, use any minimum-support projected subcode, lift with u=0, and choose k coordinate kernel directions, using unpaired positions first and overlapping the projected support where possible. Minimize the resulting expression over max(0,r−H)≤j≤min(r,D−H).

If L is dyadic and D≤H, the word instead repeats identically, so d_r(L,D)=2d_r(H,D). These cases compute every dyadic hierarchy in O(D log L) scalar operations: in the split recurrence the objective is the maximum of 2k−(H−Q), decreasing in j, and k+d_j, nondecreasing in j because generalized weights strictly increase. Check the two indices straddling their crossing. The crossing index moves monotonically with r, so one sweep gives all weights at each level. For any L when D itself is dyadic, an independent shortcut is to take the r smallest residue-fiber sizes of [0,L) modulo D; the code can prescribe arbitrary values to those D fibers. The footprint formula still applies in the shortened, non-dyadic repetition case.

For the seven-cell actual extreme run in the million-gap replay, D=4 gives **(1,3,5,7)**. Two erased positions may hide one independent ambiguity but never two. For length 32 and D=5 the hierarchy is **(8,16,24,28,32)**. These statements concern incomplete readout of an already identified extreme strip; they do not authorize altering prime gaps or show that cap three is reached on arbitrary prefixes.

## Exact replay

```js
function hierarchy(L,D){const U=Array.from({length:D},(_,i)=>Array.from({length:L},(_,j)=>(i&j)===i?1n<<BigInt(j):0n).reduce((a,b)=>a|b,0n));const d=Array(D+1).fill(L+1);const pop=x=>{let a=0;for(;x;x&=x-1n)a++;return a};function f(j,r,w){if(j===D){d[r]=Math.min(d[r],pop(w));return;}f(j+1,r,w);f(j+1,r+1,w|U[j]);}f(0,0,0n);return d.slice(1);}
function recur(L,D){
 if(D===0)return [0];
 if(D===1)return [0,L];
 let H=1;while(2*H<L)H*=2; const Q=L-H;
 if(D<=H){if(Q===H)return recur(H,D).map(x=>2*x);if((D&(D-1))===0){const A=Math.floor(L/D),B=L%D;return Array.from({length:D+1},(_,r)=>r*A+Math.max(0,r-(D-B)));}return [0,...hierarchy(L,D)];}
 const F=recur(Q,D-H);return Array.from({length:D+1},(_,r)=>{
  let z=Infinity;for(let j=Math.max(0,r-H);j<=Math.min(r,D-H);j++){let k=r-j;z=Math.min(z,k+Math.max(F[j],k-(H-Q)));}return z;
 });
}

const cases=[];
for(let L=1;L<=16;L++)for(let D=1;D<=L;D++){
 const a=hierarchy(L,D),b=recur(L,D).slice(1);
 if(String(a)!==String(b))throw Error([L,D,a,b]);
 cases.push([L,D]);
}
function exactSubspaces(L,D){
 const m=1<<D,ev=Array.from({length:m},(_,f)=>Array.from({length:L},(_,x)=>{
  let a=0;for(let t=x;;t=(t-1)&x){if(t<D)a^=(f>>t)&1;if(t===0)break;}return BigInt(a)<<BigInt(x);
 }).reduce((a,b)=>a|b,0n));
 const out=Array(D+1).fill(L+1),seen=new Set();
 function rec(W,r){
  const key=W.join();if(seen.has(key))return;seen.add(key);
  let bits=W.reduce((a,f)=>a|ev[f],0n),n=0;
  for(;bits;bits&=bits-1n)n++;
  out[r]=Math.min(out[r],n);
  for(let x=1;x<m;x++)if(!W.includes(x))rec(W.concat(W.map(y=>x^y)).sort((a,b)=>a-b),r+1);
 }
 rec([0],0);return out.slice(1);
}
let sub=0;for(let L=1;L<=12;L++)for(let D=1;D<=Math.min(L,5);D++){
 if(String(exactSubspaces(L,D))!==String(hierarchy(L,D)))throw Error([L,D]);sub++;
}
console.log({footprintRecurrenceCases:cases.length,subspaceCases:sub,millionGapRun:hierarchy(7,4),dyadicExample:hierarchy(32,5)});
```

## Archive crosswalk

- [June Keller-grid footprint](https://github.com/eliottcassidy2000/math/blob/118dc00a30e09ef63f0669437831365b7a308357/01-canon/theorems/THM-2285-centered-grid-footprint-and-generic-keller-lines.md): convert a leading-term footprint into a count of actual grid sites. Our triangular Boolean algebra makes the bound sharp, unlike an arbitrary real nonvanishing estimate.
- [September equal torsion, different generic fibers](https://github.com/eliottcassidy2000/math/blob/c53b407b72bcbd61c9a854fd9bf2056a3587780f/05-knowledge/results/continuing14_20260908_passport_independent_audit.md): distinguish a scalar invariant from its unresolved fiber. Here the fiber is linear and the projected/kernel dimensions give its exact joint support, not a geometric reconstruction theorem.
- [December dyadic reciprocity witness supports](https://github.com/eliottcassidy2000/math/blob/40ac2bbe60b387358f6d7bc09f14cd6a6fc0c683/05-knowledge/results/habiro_dyadic_reciprocity_witness_hamming_weights_20261210.md): count missing independent directions rather than isolated failures. The new code is the fast-extinction Pascal prefix, not the reciprocity code.
