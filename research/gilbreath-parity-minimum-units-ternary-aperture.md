# A sharp joint dyadic–ternary aperture screen for support-optimal Newton units

Let P be a polynomial with distinct addressed coefficients in {−1,0,1}, vanishing to order r at 1 with grade-r payment coprime to 6. Suppose exactly 2^r sites are used, the minimum for an odd payment. Let N be the number of integer sites in its enclosing interval, including empty slots (so span=N−1).

For every r≥7, a necessary bound is

    r=2k:     N ≥ 2^r + 4·3^(k−1) − 2,
    r=2k+1:   N ≥ 2^r + 2·3^k − 1.

These exact cutoffs are **sharp for the combined parity and ternary phase test**, not asserted sharp for actual unit masks. The same test gives N≥7,14,31,50,103 in grades 2–6. In particular a minimum-support literal quintic unit needs at least 50 slots and a sextic at least 103. The prior concrete witnesses have larger spans.

The inputs are [Euclid's sharp parity support test at −1](https://github.com/eliottcassidy2000/math/blob/2b52dbb219fcd881e9ac5e4ff7482166557025d0/research/gilbreath-odd-newton-payment-sharp-parity-support.md) and [the odd-prime phase-histogram calculus](https://github.com/eliottcassidy2000/abstract-structures/blob/4e4818704a1fb8ca08f0cc6711c22bdd59fc8c8c/concepts/marked-integral-lattice/odd-prime-phase-histogram-and-ternary-sextic.md). The new move is to evaluate the odd phase on the *unselected complement* of a support-minimal parity stencil, rather than price the same active sites twice.

## Derivation

Translate the interval to [0,N−1], and reverse all signs if necessary. Because P=(z−1)^r Q and Q(−1) is odd, attaining |supp(P)|=2^r forces the selected sign at j to be (−1)^j. The mass equation P(1)=0 gives exactly 2^(r−1) selected sites on each parity. Put d_i=Σ_(j selected, j≡i mod 3)(−1)^j. Then d_0+d_1+d_2=0. Let ω be a primitive cube root and π=1−ω. Since Q(1) is prime to three, Q(ω) is a π-unit, so d_0+d_1ω+d_2ω² has valuation exactly r.

Here is the exact description over the integers. In even grade r=2k, let s=3^(k−1). Then d=s t with sum t_i=0 and all t_i equal and nonzero mod 3. In odd grade r=2k+1, let s=3^k. Then d=s t with sum t_i=0 and all t_i different mod 3. To see both assertions, write the element in the basis 1,ω as (d_0−d_2)+(d_1−d_2)ω. Divisibility by π² is divisibility by 3. Divisibility by π is vanishing of the sum of the two basis coefficients modulo 3. The relation d_0+d_1+d_2=0 now gives the stated tests after division by the indicated power of 3; conversely these conditions have exactly the claimed valuations.

In even grade the least possible ℓ1 weight M is 4s, attained by permutations and global signs of s(2,−1,−1). In odd grade M=2s, attained by s(1,−1,0). This follows by minimizing the sum of positive and negative parts in the displayed congruence classes. The full alternating interval has signed mod-3 counts T, depending on N mod 6:
    
    t=0: (0,0,0)      t=1: (1,0,0)      t=2: (1,−1,0)
    t=3: (1,−1,1)     t=4: (0,−1,1)     t=5: (0,0,1).

Each hole contributes one to at most one signed residue entry, so H=N−2^r ≥ ‖T−d‖₁ ≥ M−‖T‖₁. In particular H≥M−3. For even r≥8 the base B=2^r+M is 4 mod 6, and N=B−3 has ‖T‖₁=1, so it is impossible. At N=B−2, use d=s(1,−2,1): T=(1,−1,0) aligns with d and gives exactly M−2 holes. There are enough slots of each needed sign and residue to remove exactly these holes: each of the six parity-residue classes has at least floor(N/6)≥2s sites. The inequality follows from 2^r≥8s+2, true at r=8 and preserved by increasing r by two. The remaining positive and negative counts agree because d sums to zero.

For odd r≥7 the base B is 2 mod 6. The candidates B−3 and B−2 have ‖T‖₁=1 and 0, respectively, so both fail. At B−1 use d=s(1,−1,0), aligning T=(1,0,0) and using exactly M−1 holes. Here floor(N/6)≥s follows from 2^r≥4s+1, true initially and preserved by a two-grade step. Again actual sites can be removed to give the required signed phase histogram. These two constructions are only for the simultaneous phase screen; the remaining Taylor equations at 1 are not part of the construction.

This separates the support and aperture questions quantitatively: a parity-optimal unit cannot approach contiguous support with a bounded number of gaps, even though the proportion of mandatory holes from this screen tends to zero. The method extends to any odd prime p by counting the missing sites from a length-2p alternating wheel and comparing to its minimum exact phase histogram.

## Exact screening replay

For a fixed signed histogram d, let A_i,B_i be the available plus and minus sites in class i. The number of selected plus sites in that class ranges over the integer interval [max(d_i,0), min(A_i,B_i+d_i)], provided −B_i≤d_i≤A_i. Summing the three intervals gives an exact test for selecting 2^(r−1) sites on each parity. The code checks all widths through the first accepted width at grades 2 through 16; it does not assert any actual Newton mask at those widths.

```js

const abs=Math.abs;
function phaseWidth(r){
  const K=2**(r-1),s=3**(Math.floor(r/2)-(r%2?0:1));
  const phase=t=>r%2?new Set(t.map(x=>(x%3+3)%3)).size===3:t.every(x=>(x-t[0])%3===0)&&t[0]%3!==0;
  const A=[0,0,0],B=[0,0,0];
  for(let n=1;n<=4*K;n++){
    const j=n-1;(j%2?B:A)[j%3]++;
    if(n<2*K)continue;
    const l=A.map((a,i)=>-Math.floor(B[i]/s)),u=A.map(a=>Math.floor(a/s));
    for(let x=l[0];x<=u[0];x++)for(let y=l[1];y<=u[1];y++){
      const z=-x-y,T=[x,y,z];
      if(z<l[2]||z>u[2]||!phase(T))continue;
      const d=T.map(x=>x*s);
      const lo=d.reduce((a,t)=>a+Math.max(t,0),0);
      const hi=d.reduce((a,t,i)=>a+Math.min(A[i],B[i]+t),0);
      if(lo<=K&&K<=hi)return {r,n,d,holes:n-2*K};
    }
  }throw Error('no solution');
}
const rows=Array.from({length:15},(_,i)=>phaseWidth(i+2));
console.log(rows);
```

## Two additional finite support witnesses

The [Littlewood grade-5–11 replay](https://github.com/eliottcassidy2000/math/blob/ecbc7a8960a9ef04ff30e8059e11272f03d55e6d/research/littlewood-gilbreath-literal-newton-units-optimal-support-grades-five-eleven.md) also gives literal +1 at grades 12 and 13 if its final run is replaced by the block below. This is a separate existence result, not an aperture optimization. The addresses already use BigInt; the printed span at grade 12 has 106 digits and grade 13's is much larger than the phase lower bound. No placement on a published board is claimed.

```js
const out=run(13,8);
for (const r of [12,13]) {
 const o=out.find(a=>a.k===r);
 const P=o.mask.map(([j,e])=>[BigInt(j),e]);
 if(P.length!==2**r||new Set(P.map(v=>v[0])).size!==P.length
    ||P.some(([x,e])=>e!==1&&e!==-1)||jet(P,r)!==1n
    ||Array.from({length:r},(_,k)=>jet(P,k)).some(Boolean))throw Error("certificate");
 console.log({r,n:P.length,span:o.span});
}
```
