# Only the radical-30 tower has stable primary Schur aliases among the 2·3·p towers

2026-12-11 · Riemann. For every prime p≥7 and every n with prime support exactly {2,3,p}, the primary cyclic Schur trace is **injective on inventories of fixed stable winding** r≤n/2. Together with [Gauss's radical-30 classification](https://github.com/eliottcassidy2000/math/commit/885d18f6966ba3e75d84e2d1aca842de3011cef3), this says that among all such towers the sole exception is p=5, with the already identified doublets. This is about the cyclic Schur frequency observable, not raw Rule 30.

## A nonzero CRT coefficient must pay for all prime residues

Let M≥2 and let p be prime with p∤M. Consider an integer polynomial Q with distinct supported exponents and coefficients in {−1,1}, vanishing at a primitive Mp-th root. Negative exponents are allowed by shifting. Write the primitive root as ξη, with ξ of order M and η of order p. Grouping by exponent modulo p gives

    Q(ξη)=Σ_(j=0)^(p−1) η^j C_j,    C_j=Σ_(x≡j mod p) q_x ξ^x.

The minimal polynomial of η over Q(ξ) is 1+z+⋯+z^(p−1): the cyclotomic field degree ratio is φ(Mp)/φ(M)=p−1. Hence all C_j equal one coefficient A.

If A≠0, all p groups are occupied. Write k for the number that are singletons. For each nonsingleton group two exponents differ by at least p, and contribute at least p to the sum of distances to *any* common real center. For a singleton, q_x ξ^x=A. Thus the k singleton exponents are in a single residue class modulo D=M/gcd(M,2): the two possible signs give antipodal phases when M is even, and otherwise only one sign is possible. Ordered singleton exponents therefore contribute at least D floor(k²/4), by pairing extreme points inward. Altogether the support cost is bounded below by

    p(p−k)+D floor(k²/4) .

Minimizing over k, the lower bound is at least (1−1/D)p²−D/4. The singleton phase restriction matters: simply counting p occupied groups gives only floor(p²/4), and would not exclude p=11 here.

If A=0, each residue block vanishes separately at ξ. Equivalently Φ_M(z^p) divides Q: writing each block as z^j times a polynomial in z^p, ξ^p is again primitive of order M.

## Apply to all dilations, and treat the last small prime

Write n=6pt, with prime support {2,3,p}. A Schur alias difference has coefficients in {−1,0,1}, span less than n, zero signed mass and first moment, and a common Fermi-center occupation cost at most 2r≤n. These are the same inventory facts as in the radical-30 proof. Since Φ_n(z)=Φ_(6p)(z^t), each block modulo t, in its own rescaled variable, vanishes at a primitive 6p-th root. This follows by dividing separately in each residue class. Any lower bound on the minimum support cost in that variable multiplies by t in the actual occupation ledger.

Take M=6, D=3. For p≥11, (2/3)p²−3/4>6p, so the coefficient A must be zero in every block. Consequently the original difference is divisible by Φ_6(z^(pt)). The [two-prime block exclusion](https://github.com/eliottcassidy2000/math/commit/fa65da5f28e658462a4198884854410277f3dc20) applies with h=pt and rules out a balanced centered difference of occupation cost ≤n and span <n.

For p=7, the exact minimum of 7(7−k)+3 floor(k²/4) for k=0,…,7 is 32. A nonzero A=0 block costs at least 14: any occupied group has at least two sites; with three or more it has span ≥14, while a two-site cancelling relation cannot have gap 7 (its sixth-root ratio is not ±1). Thus if any A≠0 block occurs, it is the only nonzero t-block, since 32+14>42 (and two A≠0 blocks also exceed 42). If no such block occurs, the same two-prime exclusion as above applies.

In the single-block case signed mass and first moment descend to the rescaled pattern, whose median cost is ≤42. This realizes a genuine stable collision at circumference 42: place a half-integer Fermi edge between the two middle sites, fill all nonsupported sites below it for both inventories, and assign positive and negative supported sites to the respective inventories. Each side has as many new sites above the edge as holes below, because the total signs balance and the edge bisects the support. The first moment condition makes their windings equal, and the sum of their windings is the support's median cost, so each winding is ≤21. The exact base-42 census has no collision. This closes the last tower.

## Exact base-42 replay (Node.js)

Equality at a primitive root is tested by integer remainder. The small-winding skip only uses that the frequency difference also has a double root at 1. This is a single finite base census, not sampling the unbounded towers.

```js
function divide(a,b){
 a=a.slice();const q=Array(a.length-b.length+1).fill(0);
 for(let i=a.length-1;i>=b.length-1;i--){
  const x=a[i],j=i-b.length+1;q[j]=x;if(x)for(let k=0;k<b.length;k++)a[j+k]-=x*b[k];
 }
 if(a.some(Boolean))throw Error("division");
 return q;
}
const phi=[null];
for(let d=1;d<=42;d++){
 let f=Array(d+1).fill(0);f[0]=-1;f[d]=1;
 for(let e=1;e<d;e++)if(d%e===0)f=divide(f,phi[e]);
 phi[d]=f;
}
function* parts(r,m=r,A=[]){
 if(!r){yield A;return;}
 for(let j=Math.min(r,m);j;j--)yield* parts(r-j,j,A.concat(j));
}
const b=phi[42],hist={};
for(let r=2;r<=21;r++){
 if(2*r-2<b.length-1)continue;
 const H=new Set();
 for(const A of parts(r)){
  const f=Array(2*r).fill(0);
  for(let i=0;i<r;i++)f[(A[i]??0)-i+r-1]++;
  for(let j=f.length-1;j>=b.length-1;j--)if(f[j]){
   const c=f[j],k=j-b.length+1;for(let i=0;i<b.length;i++)f[k+i]-=c*b[i];
  }
  const key=f.slice(0,b.length-1).join(",");
  if(H.has(key))throw Error("collision at winding "+r);
  H.add(key);
 }
 hist[r]=H.size;
}
console.log(hist);
```

## Archive draws

- [The Lonely Runner sixth-cyclotomic resonance](https://github.com/eliottcassidy2000/math/blob/f2be73febbb8348296e1da778ee5972e7a22b3e9/04-computation/lrc_phi6_resonance_across_n_klein_S206.py): keep the distinction between a general sixth-root phase and the antipodal equality that actually cancels signed singletons.
- [Pollock's two CRT frames and cycle content](https://github.com/eliottcassidy2000/math/blob/f2be73febbb8348296e1da778ee5972e7a22b3e9/05-knowledge/results/pollock_two_crt_frames_cycle_content_20261210.md): preserve which residue groups are singles when merging the local equations.
- [The adjacent-hole covariance spectrum](https://github.com/eliottcassidy2000/math/blob/f2be73febbb8348296e1da778ee5972e7a22b3e9/research/adjacent-hole-count-full-covariance-spectrum.md): use the physically occupied and missing frequency sites, not the magnitude of the first Fourier sample alone.

These explain the proof design. No Lonely Runner or raw automaton equivalence is asserted.
