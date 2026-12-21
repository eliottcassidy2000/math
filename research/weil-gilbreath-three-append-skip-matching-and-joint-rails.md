> **Withdrawn as a right-edge certificate.** These append folds do not invert by taking absolute differences: `z[i+1]=|z[i]-y[i]|` implies that `y[i]` can be either the sum or the absolute difference of the adjacent (z) values. For a counterexample, (d_0=2), (y=(1,1)), (z=(0,1,0)) are compatible but the skip difference is zero. Thus the skip-matching bound and the joint magnitude-rail transfer below are invalid for append folds. The matching bound `ceil(M_i/2)` and the stride-two parity-chain bound remain valid. See the [independent exact-fold results](https://github.com/eliottcassidy2000/math/blob/main/research/weil-gilbreath-three-gap-exact-span-and-two-guard-frontier.md).

# Three successive arbitrary right-edge appends from a marked skip matching

This combines Hadamard's [two-append matching](https://github.com/eliottcassidy2000/math/blob/002fee8d6e7b83c2783ce7e81042fd02d5616d78/research/gilbreath-two-step-uniform-right-edge-matching.md), Neményi's [two-layer skip inequality](https://github.com/eliottcassidy2000/math/blob/140d13406990f7e14e73d74988dc8e34c07ac637/research/nemenyi-gilbreath-multistep-skip-matchings-and-cap-two-law.md), and Cauchy's [Pascal residue chains](https://github.com/eliottcassidy2000/math/blob/9e5e62022ffe2a6b2cadd67937061cd61edb5202/research/cauchy-gilbreath-pascal-lift-residue-chain-mass.md). The new step is an overload bound uniform over *two* unknown old appends, not just a mass bound.

Keep d[0..w-1] of the old nonnegative integer right edge, with any uninspected old tail binary. The three independent entering values range over [1,A], [1,B], [1,C]. If the full old edge is shorter, take w equal to its length. Let M_i be the maximum matching on the consecutive edges (j,j+1) of weights d_j, j>=i. Let K_i instead be the maximum matching among skip edges (j,j+2), j>=i, same weights; it is the sum of the two independent parity-rail matchings. Both are defined to be zero for i>=w.

For the first new edge y, fold the integer interval [1,A] through each old driver: the upper endpoint U_i of the exact interval at depth i is max(|d_i-lo|,|d_i-hi|) at the next depth; the new lower endpoint is the distance of d_i to the old interval. Integer contiguity is preserved by the fold. For the second new edge z, let P_i be the minimum parity mass on sites i to w+1 subject to z_j XOR z_(j+2) = d_j modulo 2, for i<=j<w. Each rail has two complementary solutions; choose its smaller mass. For all admissible z, set L_i=max(K_i,P_i), with L_(w+2)=0.

A sufficient three-append test is:
- U_w<=1;
- B<=1+M_0, and d_i<=1+M_(i+2) for 0<=i<w;
- C<=1+L_0, and U_i<=1+L_(i+2) for 0<=i<w.

Indeed, if e_i<=1+sum_{j>i}e_j at each i then the set of safe entering heights for a finite edge e contains [0,1+sum e], by pulling back [0,1] through its absolute folds in reverse. The one-layer triangle bound pays the relevant y suffix by M_(i+2), so y has no overload. Its last site is binary by the interval calculation. Therefore every second append in the box is safe at z_(w+1). For z we have z_i-z_(i+1)<=y_i<=U_i. Meanwhile
`d_j = ||z_j-z_(j+1)|-|z_(j+1)-z_(j+2)|| <= |z_j-z_(j+2)|.`
Summing along the skip matching gives at least K_(i+2) units on the suffix after i+1, and reducing the same two folds modulo 2 gives at least P_(i+2). Thus z has no overload through i=w-1; at i=w it uses y_w<=1; at the last site it uses z_(w+1)<=1. This proves all three bounds for the truncated edges. Every unused old driver is binary, and once a layer is binary at the marked cut, it stays binary through such a tail. Inducting on the three layers therefore gives the full-edge conclusion too. These suffix estimates hold simultaneously on the same hypothetical tapes; no independent choice of favorable intermediate heights enters the proof.

## Exact min-plus refinement, before binary entry

On the same two rails impose both |z_j-z_(j+2)|>=d_j and z_j-z_(j+2) congruent to d_j mod 2. If G bounds z (e.g. the maximum of d,A,B), the exact minimum of this *relaxed* model is a stronger substitute for L_i. With one rail written consecutively, a step of weight x maps a suffix cost F(v) to the cost at site value u:
`u + min(F(v): v<=u-x or v>=u+x, v≡u+x mod 2, 0<=v<=G).`
Two parity prefix minima and two suffix minima compute each step in O(G). The rails really split in this relaxation because the constraints only see stride two. The lower bound may be strict for actual two-layer folds, which share middle variables. Even on a 3-site rail of weights (2,1) with G>=2, the matching lower bound is 2 and the parity lower bound is 1, but their joint minimum is 3 (e.g. 2,0,1). The recurrence was verified against exhaustive enumeration on 2,829 short rail/cap pairs.

## Structural cross-index

- [Marked path-jet / quartet factors](https://github.com/eliottcassidy2000/abstract-structures/blob/e933c260ecfa8ff94cfc9e62f4456075e5e43df2/concepts/marked-path-jet-comparison/gilbreath-exceptional-edge-raw-quartet-factor-replay.md): keep the exact image when eliminating a scalar source, as in the interval U. Its independence test does **not** justify independent choices of U_i across depths.
- [Chan–Pak module reset](https://github.com/eliottcassidy2000/abstract-structures/blob/4b60439b9250f23481285ae7f2579216edef828e/concepts/rooted-size-change/chan-pak-module-reset-factor-budget.md): the passed binary frontier is a forward-invariant image, so information past it may be discarded for the exit-height test. This does not preserve exact suffix values.
- [Reed–Muller tournament tiling / ordered Pascal phases](https://github.com/eliottcassidy2000/math/blob/84e1725f5210fa76e3d160ce8b5b56ecb39a0927/research/shannon-gilbreath-all-pascal-phase-minplus-32-step-rectangles.md): at stride two the phase domain splits into two free bits. The rail cost refinement above replaces binary Hamming costs along each independent rail with costs conditioned on compatible integer heights; the intermediate fold constraints are still omitted.

The missing infinite input is a recharge estimate on actual consecutive-prime right edges, not a bigger finite box.

### Replay for the joint rail cost

```js
const rail = (d,G)=>{let F=Array.from({length:G+1},(_,j)=>j);
for(const x of [...d].reverse()){let L=[],H=[];for(let p=0;p<2;p++){let l=Infinity,h=Infinity; L[p]=[];H[p]=[];for(let j=0;j<=G;j++){if(j%2===p)l=Math.min(l,F[j]);L[p][j]=l;if((G-j)%2===p)h=Math.min(h,F[G-j]);H[p][G-j]=h;}}
F=F.map((_,v)=>{const p=(v+x)%2;return v+Math.min(L[p][v-x]??Infinity,H[p][v+x]??Infinity);});}return Math.min(...F);};
let n=0;
for(let G=1;G<=5;G++) for(let len=0;len<=4;len++) for(let mask=0;mask<(G+1)**len;mask++){
  const d=Array.from({length:len},(_,i)=>Math.floor(mask/(G+1)**i)%(G+1));
  let brute=Infinity;
  function visit(v,i,s){
    if(i===len){brute=Math.min(brute,s);return;}
    for(let w=0;w<=G;w++) if(Math.abs(w-v)>=d[i] && !((w-v-d[i])&1)) visit(w,i+1,s+w);
  }
  for(let v=0;v<=G;v++)visit(v,0,v);
  if(rail(d,G)!==brute)throw Error(JSON.stringify({d,G}));
  n++;
}
console.log(n,rail([2,1],2)); // 2829 3
```
