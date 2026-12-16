# A quadratic cap for the two-block Gilbreath prime-wheel obstruction

In the [Pascal-submask dilation](https://github.com/eliottcassidy2000/math/blob/09b5b97dfb87bc760fac189bfaf5dc515525a6ba/research/fermat-gilbreath-dyadic-submask-first-hit-and-two-block-prime-wheel.md), let the dyadic width be b, support j+{submasks of f}, and gap C or C+Ka according to the mask. Fix an odd prime p not dividing C. Take two distinct letters mod p, with independent starting residues permitted for their blocks. If both blocks can avoid multiples of p at all b+1 addresses, then
```
       b ≤ p²/2.
```
This improves the earlier general cutoff that needed a dyadic period at least 2(p−1) times (p−1). It is an obstruction to these specific synthetic prime-gap lifts, not a height bound on arbitrary consecutive-prime triangles.

## Period and interval argument

Divide residues by C. If K≡0 mod p, both blocks are all 1 and b≤p−2, so suppose their normalized perturbations are distinct. A full support likewise has no two distinct legal perturbations once b≥p−1: at most one can give zero increment. For any other support let i be its highest missing bit, R=2^(i+1), and k=b/R. The support repeats with cyclic period R, even after translating by j. The missing bit gives an unbroken run of at least R/2 zero cells in each cyclic period. If k=1 the linear cut splits a run into at most two, each of length at most p−2, so b≤4(p−2). This weaker linear estimate is already below p²/2 for all p (since p²/2−4(p−2)=(p−4)²/2).

If k≥2, there are ≥k−1 complete copies of a chosen R/2-cell filler run inside the linear block, with starts separated by R. A full period's increment is R plus the perturbation times the number of marks in one period. The latter count is a nonzero power of two mod p, so the two letters cannot both have zero period increment. Use the one whose increment Δ is nonzero. The complete runs visit translates of a consecutive set of R/2+1 residues, with translate set a consecutive progression of k−1 multiples of Δ. If either set already covers the field the block fails. Otherwise [Cauchy–Davenport](https://doi.org/10.1112/jlms/s1-10.1.30) gives union size at least min(p,R/2+k−1). Legality requires R/2+k−1 < p, so k≤p−R/2. Consequently b≤R(p−R/2)≤p²/2. This argument uses actual visited addresses within the candidate block, not just its total gap.

## Sharp finite widths through 29

Normalize C=1. Scan the two possible letters by scanning pairs of distinct perturbations d mod p. For each d, a block is legal iff the unshifted visited residues fail to cover the field, because a start can then place its forbidden zero at any missing residue. Reversal is retained as a distinct mask when its support differs. The exact largest dyadic widths where two letters are possible:

| p | 3 | 5 | 7 | 11 | 13 | 17 | 19 | 23 | 29 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Maximum b | 2 | 8 | 16 | 32 | 32 | 64 | 64 | 128 | 128 |
| Masks at maximum | 2 | 2 | 4 | 14 | 44 | 20 | 73 | 20 | 163 |

At p=3 the obstruction already starts at width 4, even with two independently chosen starts and freely chosen distinct amplitudes. The table uses the proved quadratic cap to exclude all unscanned larger widths.

```js
function scan(p,b){
 const full=(1<<p)-1;
 let masks=0,cases=0,best=null,varBest=0;
 for(let f=0;f<b;f++){
  if(f===b-1 && b>=p-1)continue;
  if(b-1-f>2*(p-2))continue;
  let S=[];for(let a=f;;a=(a-1)&f){S.push(a);if(!a)break;}S.reverse();
  if(S.some((x,i)=>i&&x-S[i-1]>p-1))continue;
  let c=0;
  for(let j=Math.max(0,b-1-f-(p-2));j<=Math.min(b-1-f,p-2);j++){
   let e=[];const hits=new Uint8Array(b);for(let s of S)hits[j+s]=1;
   for(let d=0;d<p;d++){
    let r=0, seen=1;
    for(let i=0;i<b;i++){r=(r+1+d*hits[i])%p;seen|=1<<r;if(seen===full)break;}
    if(seen!==full)e.push(d);
   }
   if(e.length>=2){c++;cases+=e.length*(e.length-1)/2;if(!best||e.length>best[2].length)best=[f,j,e];}
  }
  masks+=c;
 }
 return [p,b,masks,cases,best];
}
const ps=[3,5,7,11,13,17,19,23,29];
const expected=[[2,2],[8,2],[16,4],[32,14],[32,44],[64,20],[64,73],[128,20],[128,163]];
for(let i=0;i<ps.length;i++){
 const p=ps[i];let last=null;
 for(let b=1;2*b<=p*p;b*=2){const z=scan(p,b);if(z[2])last=[b,z[2]];}
 if(String(last)!==String(expected[i]))throw Error("threshold");
}
```
