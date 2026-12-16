# A cost-minimal 1,024-gap wheel-78 reset, with a last-gap phase test

**Finite exact construction and general phase lemma.** A single-turn **1,024-gap** tape on the wheel through 13 attains the global minimum **314 uses of gap 78**, and at some marked rotations its wall really becomes permanently 1. At other rotations the very same extinct interior leaves the wall alternating forever. This is not a consecutive-prime construction.

Normalize raw gaps 6,12,78 to 1,2,13, with wheel modulus 5005. The [all-turn residue potentials](https://github.com/eliottcassidy2000/math/blob/7ec70169744cdb6fdd71c75f9937d352a47ba8fd/research/gilbreath-wheel78-all-turns-exact-pareto-frontier.md) give 314 long gaps and 618 total gaps as separate one-turn lower bounds. In particular a 512-gap dyadic single-turn return is impossible. At normalized phase 1, dynamic programming for 314 long steps gives a 1,032-step path; merge eight specified successive pairs of short unit steps into length two, keeping the first step one. This eliminates one endpoint per merge and changes neither winding nor long-gap count. When lifting the normalized phase to raw endpoints, choose the initial raw mark odd and 2 mod 3, ensuring the previous endpoint at gap 4 and all the later multiple-of-six endpoints avoid 3.

## Why the last gap can decide the stopped wall

Let h be the normalized periodic gap row, D its absolute difference map, and a_t the raw even seam, a₀=4, with a_(t+1)=|a_t−6(D^t h)_0|. Work with a_t/6 starting at 2/3. Introduce two companions U,V starting at 0 and 1, exposed to the same integer taps. They remain adjacent integers: every fold occurs at an integer, so its restriction to the current unit interval is affine with slope ±1. Thus exactly
```
a_t/6 = (U_t + 2 V_t)/3.
```
Modulo two, the companion U at dyadic depth P=2^b is exactly h_(P−1) mod 2. Indeed the sum of its taps is the sum of the parity rows; the coefficient of h_j is sum_(t=j)^(P−1) binom(t,j)=binom(P,j+1), which is odd only for j=P−1. V has opposite parity. If a_P lies below 6, the two integer companions must be 0 and 1 in some order, and **a_P=2 iff the last gap is odd in normalized units**; otherwise a_P=4. More generally this fixes the residue class up to sign mod 12 without that height hypothesis.

If the interior has vanished and the wall is 1 or 3, a constant seam 2 resets it to 1 on the next step; a constant seam 4 alternates it. Thus zero interior does not by itself give a wall reset. This is an exact integer-lift adjunct to the [curried Pascal observer](https://github.com/eliottcassidy2000/math/blob/fc9d398fc3355d1f7844c5ad36219fa55f32d602/research/gilbreath_four_zero_tile_curried_pascal_boundary_20261213.md). The cyclic Ducci comparison in [Breuer's integer difference-sequence paper](https://www.fq.math.ca/Scanned/36-5/breuer.pdf) informs the distinction between extinction of the cyclic interior and behavior of a separately attached marked boundary. The [two-port frontier](https://github.com/eliottcassidy2000/math/blob/c2452c7b944da67722c0980b9509b77243a2e8ee/research/gilbreath-wheel78-two-port-transfer-no-multiturn-discount.md) likewise retains a seam, but its seam carries return cost, not an absolute-difference phase.

## Exact phase census for this one tape

The cyclic interior first vanishes at depth 1,024. Of its 317 marked rotations (legal preceding 4 and following 6), **245** have terminal seam 2 and **72** terminal seam 4. All keep the final wall in {1,3}. Normalized mark 3312 has the smallest post-reset maximum among these permanent-reset rotations, 35; its last wall >3 occurs at depth 17, and its wall is permanently 1 from 1,025. Mark 1927 trades a higher early maximum for the earliest return to {1,3} among those rotations, from depth 10. These are optima over the phases of the displayed tape only, not over all wheel words. In particular this note does not find a 78-gap tape with an entirely cold post-reset history.

```js
function make(x,k0,final){
 const M=5005,W=k0+1,P=[5,7,11,13],ok=i=>P.every(p=>(x+i)%p!==0);
 const hi=new Int16Array((M+1)*W).fill(-1);
 const par=new Uint8Array((M+1)*W);
 hi[W]=1;
 for(let i=1;i<=M;i++) if(ok(i))for(const d of [1,2,13]){
  if(i+d>M||!ok(i+d)||(i+d===M&&d!==final))continue;const e=+(d===13);
  for(let k=0;k+e<W;k++)if(hi[i*W+k]>=0&&hi[i*W+k]+1>hi[(i+d)*W+k+e]){
   hi[(i+d)*W+k+e]=hi[i*W+k]+1;par[(i+d)*W+k+e]=d;
  }
 }
 let words=[],i=M,k=k0;
 while(i>1){let d=par[i*W+k];if(!d)return [];
  words.push(d);i-=d;k-=+(d===13);
 }
 return [1,...words.reverse()];
}

const V=make(1,314,2), merges=new Set([1,4,9,15,22,25,34,37]);
if(V.length!==1032)throw Error("base length");
let W=[];
for(let i=0;i<V.length;i++){
 if(merges.has(i)){if(V[i]!==1||V[i+1]!==1)throw Error("not two unit gaps");W.push(2);i++;}
 else W.push(V[i]);
}
if(W.length!==1024||W.reduce((a,b)=>a+b)!==5005||W.filter(x=>x===13).length!==314)
 throw Error("return budget");

function phases(W){
 const n=W.length,M=5005,ok=x=>[5,7,11,13].every(p=>x%p!==0);let u=1, S=[];
 for(let j=0;j<n;j++){
  if(!ok(u))throw Error("wheel");
  if(W[j]===1&&ok((u+3336)%M))S.push({j,u,last:W[(j+n-1)%n],a:4,w:[1,3,5,7],max:0,high:0,count3:0});
  u=(u+W[j])%M;
 }
 if(u!==1)throw Error("closure");
 let h=Uint8Array.from(W), v=new Uint8Array(n),zero=0;
 for(let t=0;t<n;t++){
  for(let p of S){p.w=p.w.map(w=>Math.abs(w-p.a)); p.a=Math.abs(p.a-6*h[p.j]);
   if(t&&p.w.some(w=>w!==p.w[0]))throw Error("unsynced");
   if(t){p.max=Math.max(p.max,p.w[0]);if(p.w[0]>3)p.high=t+1;if(p.w[0]===3)p.count3++;}
  }
  let nz=0;for(let i=0;i<n;i++){v[i]=Math.abs(h[i]-h[(i+1)%n]);nz|=v[i];}
  [h,v]=[v,h];if(!nz&&!zero)zero=t+1;
 }
 return {S,zero};
}

const {S,zero}=phases(W),permanent=S.filter(p=>p.a===2);
if(S.length!==317||permanent.length!==245||zero!==1024||
 S.some(p=>p.a!==(p.last%2?2:4)||p.w.some(x=>x!==1&&x!==3)))
 throw Error("phase census");
const f=S.find(p=>p.j===675),g=S.find(p=>p.j===386);
if(f.u!==3312||f.high!==17||f.max!==35||f.w[0]!==3||
 Math.min(...permanent.map(p=>p.max))!==35||
 g.u!==1927||g.high!==9||Math.min(...permanent.map(p=>p.high))!==9)
 throw Error("marked extremes");
```
