# Exact worst average gap for a programmable Gilbreath parity edge

The [cap theorem](https://github.com/eliottcassidy2000/math/commit/59df9a532361155d9e3f030b8050ed9be7904a4c) gave the minimum possible *largest* half-gap for prescribing any parity edge on a fixed odd wheel Q at scale d. The minimum worst-case *asymptotic mean* has a different extremizer: constant gap parity can be strictly cheaper.

Let q=Q/gcd(Q,d)>1. In increasing order on the periodically repeated unit sites modulo q, form the maximal runs of sites of the **same integer parity**. The run lengths repeat after translation by q, even though their colors reverse. Let R be the number of runs in that length period. Let I be the maximum number of nonconsecutive singleton runs on the cycle of R runs (a singleton is a run with one site). Then the sharp worst-case mean half-gap is
```
d q / (R−I).
```
It is attained by an eventually periodic gap-parity word from any fixed unit seed, and the realization uses at most the optimal hard cap 2dJ(q). The case q=1 is unrestricted and gives mean 2d, attained by all even requests.

## Why the same-parity runs give the exact cost

Triangular Pascal inversion identifies all requested edge words with all requested scaled gap-parity words. The latter can equivalently specify the absolute parity of each next site. Once these absolute parities are fixed, greedy placement at the earliest next legal site is jointly optimal for **every prefix**, even among offline placements: by induction the greedy position is no later than any competing position. In scaled coordinates the legal sites are a translate of the units modulo q, so the run lengths do not depend on the seed or the translation.

After the initial partial run, a greedy walk enters every run it visits at its first site. Starting at the first site of a run of length L, it can go to the first site of the next run by changing parity immediately (one step). Its only other way to leave is to visit all L sites and request the current parity once again, jumping over the next run to the first site of the following run (L steps). Waiting inside a run and then changing parity is never faster in step count than changing immediately. For L≥2 the second exit cannot save steps over two immediate switches. For L=1 it saves exactly one. The saving jumps have disjoint two-run supports, so their starts must be nonconsecutive singleton runs.

Thus one period traverses R runs, and can cost as few as R−I steps by tiling with the optimal singleton-start dominoes and remaining single runs. A chain of b consecutive singleton runs contributes ceil(b/2) independent starts. For an odd q>1 there is at least one nonsingleton: the φ(q) circular unit gaps cannot all be odd because their sum is q and φ(q) is even. The singleton chains therefore repeat between nonsingleton separators; allowing multiple periods does not increase savings per period. In an arbitrary walk the incomplete end runs and end periods change the bound by only a bounded amount for this fixed wheel. It follows that the largest attainable limsup of the greedy mean, over all requests, is exactly the displayed ratio. To attain it from any seed, follow consecutive units to the first site of a chosen optimal tiling, then repeat the tiling. Its absolute parities flip each spatial period, but its **gap** parities repeat without doubling. The resulting eventually periodic parity edge follows from the rational Pascal transform, as in the cap theorem.

## Examples at scale three

| Wheel through | Reduced q | R | I | Worst mean half-gap |
|---|---:|---:|---:|---:|
| 5 | 5 | 3 | 1 | 15/2 |
| 7 | 35 | 17 | 6 | 105/11 |
| 11 | 385 | 163 | 58 | 11 |
| 13 | 5005 | 1903 | 676 | 15015/1227 |
| 17 | 85085 | 29927 | 10597 | 255255/19330 |
| 19 | 1616615 | 531389 | 187747 | 4849845/343642 |

For q=35 at reduced coordinate 1, an explicit greedy extremizer is the scaled gap period (2,6,3,4,2,4,2,2,6,2,2), with the lone odd gap at index 2. It traverses 35 units in 11 steps. The all-even request instead has mean 35/12 in scaled units, strictly smaller; nevertheless that all-even request is enough to force the optimal hard cap. A compatible original start at d=3 and Q=105 is 38, since its residue modulo 35 is 3 and its residue modulo 3 is nonzero.

This follows the [wheel-gap obstruction](https://github.com/eliottcassidy2000/math/commit/61b673de6157ccb3d4afe5e010edfa3478216474) but changes from asking how far a single prescribed interval may jump to how many jumps an entire parity request can force. The old [sole-entry tournament gluing](https://github.com/eliottcassidy2000/math/commit/5f8d3c79e51be5514e4a239a28d7950385652ac6) suggests taking the first site as a marked entry. The nonconsecutive savings parallel the independent choices in [seam-retention blocks](https://github.com/eliottcassidy2000/math/commit/5d505cbbc46f89507440d9761e58b5290ca272f0), but here the carrier is a cycle of equal-color runs. No consecutive-prime realization or estimate is implied.

```js
function gcd(a,b){return b?gcd(b,a%b):a;}
function model(q){
 const u=[];for(let j=0;j<q;j++)if(gcd(j,q)===1)u.push(j);
 const g=u.map((x,i)=>(u[i+1]??u[0]+q)-x);
 const cut=g.findIndex(v=>v%2), runs=[];let n=0;
 for(let j=1;j<=g.length;j++){n++;if(g[(cut+j)%g.length]%2){runs.push(n);n=0;}}
 const cut2=runs.findIndex(v=>v>1);
 if(cut2<0)return [u,runs.length,Math.floor(runs.length/2)];
 let skip=0,b=0;
 for(let j=1;j<=runs.length;j++){if(runs[(cut2+j)%runs.length]===1)b++;else{skip+=Math.ceil(b/2);b=0;}}
 return [u,runs.length,skip];
}
for(const [q,R,I] of [[5,3,1],[35,17,6],[385,163,58],[5005,1903,676],[85085,29927,10597],[1616615,531389,187747]]){
 const [u,rr,ii]=model(q);if(rr!==R||ii!==I)throw Error(q);
 if(q>385)continue;
 // Independent graph check: transform length so optimal cycles have total zero.
 const n=u.length,C=R-I, E=[];
 for(let i=0;i<n;i++)for(let b=0;b<=1;b++){
  let j=i+1;
  while(((u[j%n]+Math.floor(j/n)*q-u[i])&1)!==b)j++;
  E.push([i,j%n,C*(u[j%n]+Math.floor(j/n)*q-u[i])-q]);
 }
 let v=new Array(n).fill(0);
 for(let k=0;k<n;k++){
  let w=v.slice();for(const [i,j,c] of E)w[j]=Math.max(w[j],v[i]+c);
  if(k===n-1&&w.some((x,i)=>x!==v[i]))throw Error('positive cycle');
  v=w;
 }
 let found=false;
 for(let i=0;i<n;i++){
  let u0=new Array(n).fill(-Infinity);u0[i]=0;
  for(let k=0;k<C;k++){let w=new Array(n).fill(-Infinity);for(const [j,l,c] of E)w[l]=Math.max(w[l],u0[j]+c);u0=w;}
  if(u0[i]===0){found=true;break;}
 }
 if(!found)throw Error('no extremizer');
}

```
