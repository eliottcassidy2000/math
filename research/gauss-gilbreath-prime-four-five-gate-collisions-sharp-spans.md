# Four- and five-gate syndrome collisions occur on primes at sharp span 48

The [formal tensor classification](https://github.com/eliottcassidy2000/math/blob/dbb43e057c00d412be7d7a3a8c029578d83ac3c1/research/gilbreath-pascal-syndrome-tensor-four-five-collisions.md) has strict consecutive-prime realizations for both the invisible four-set cross and the invisible five-set. At height 5 (six odd primes) impose equal span, equal pointwise mod-eight marks, no comparison ties, and exactly four or five individually visible gate changes. Require the source coefficient vectors to agree mod 4 but disagree mod 8. The global minimum span is **48 in both cases**. To change the *current apex* as well, the sharp spans are **54 for four** and **58 for five**.

| Flip count | Span | Starts | Relative offsets | Apices |
|---|---:|---|---|---|
| 4 | 48 | 347933 / 3894133 | 0,18,24,26,36,48 / 0,18,24,34,36,48 | 1,1 |
| 5 | 48 | 708479 / 1142311 | 0,2,14,18,38,48 / 0,10,22,42,46,48 | 2,2 |
| 4 | 54 | 736037 / 23112829 | 0,2,14,24,26,54 / 0,18,22,24,34,54 | 5,1 |
| 5 | 58 | 11480659 / 1023163 | 0,4,10,12,24,58 / 0,4,10,36,40,58 | 1,5 |

The first witness moves a single relative site by 8. At minimal response span the ordinary apex can stay unchanged even though the full source response distinguishes the chambers. The last two examples show exactly how much additional span is needed to see the effect in that apex.

## Exhaustive exclusion below the claimed spans

Enumerate positive five-part half-gap compositions. For starts above 11, the protected offsets must miss a residue at each of 3,5,7,11. The actual exceptional starts 3,5,7,11 all have tied comparisons. Later tests use only necessary wheel conditions until the final trial-division witnesses. The only individually invisible gate at height 5 is (3,1), bit 5 in increasing height and column order, by Lucas on the cover count. Exclude its change. Group by relative mod-eight marks and source mod-four vectors, then retain exact flip counts and different mod-eight vectors. This covers all eligible prime shapes at every smaller span, not only those reached by a finite prime scan.
```js
function scan(max){const out=[];const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c;};const w4=[],w5=[];
function canon(g){const a=g.slice(),Z=a.map((_,i)=>Array.from({length:6},(_,j)=>j===i?-1:j===i+1?1:0));let k=0,w=0;for(let t=4;t>0;t--)for(let i=0;i<t;i++){const z=a[i+1]-a[i];if(z===0)return null;const s=z<0?-1:1;if(z<0)w|=1<<k;k++;a[i]=Math.abs(z);Z[i]=Z[i].map((x,j)=>s*(Z[i+1][j]-x));}return [w,Z[0],a[0]];}
function wheel(p,qs){return qs.every(q=>new Set(p.map(x=>x%q)).size<q);}
for(let h=5;h<=max;h++){const K=new Map(), sols=[];let seen=0;
function dfs(n,g){if(g.length===4){if(n<1)return;g=[...g,n];const p=[0];g.forEach(t=>p.push(p.at(-1)+2*t));if(!wheel(p,[3,5,7,11]))return;const z=canon(g);if(!z)return;seen++;const [w,vec,apex]=z;const res=p.map(x=>x%8).join("");const ck=vec.map(x=>x&3).join("");for(const other of K.get(res+":"+ck)??[]){const f=w^other[1],nc=pop(f);if(!(f&32)&&(nc===4||nc===5)&&vec.some((v,i)=>((v-other[2][i])&7)!==0))sols.push([other,[p,w,vec,apex],nc,f]);}
const k=res+":"+ck;if(!K.has(k))K.set(k,[]);K.get(k).push([p,w,vec,apex]);return;}
for(let i=1;i<=n-(4-g.length);i++)dfs(n-i,[...g,i]);}
dfs(h,[]);out.push([2*h,seen,sols.length,sols]);}
return out;}
const r=scan(29).flatMap(([s,,n,W])=>W.map(w=>[s,...w]));
for(const [h,x,y] of [[4,48,54],[5,48,58]]){
 if(r.find(u=>u[3]===h)?.[0]!==x
 ||r.find(u=>u[3]===h&&u[1][3]!==u[2][3])?.[0]!==y)throw Error("span");
}
const V=[
 [347933,3894133,[0,18,24,26,36,48],[0,18,24,34,36,48],4,1,1],
 [708479,1142311,[0,2,14,18,38,48],[0,10,22,42,46,48],5,2,2],
 [736037,23112829,[0,2,14,24,26,54],[0,18,22,24,34,54],4,5,1],
 [11480659,1023163,[0,4,10,12,24,58],[0,4,10,36,40,58],5,1,5]
];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
for(const [a,b,X,Y,h,x,y] of V){
 if(a%8!==b%8||!r.some(([s,U,W,j])=>j===h&&U[0].join()===X.join()&&W[0].join()===Y.join()&&U[3]===x&&W[3]===y))throw Error("marked witness");
 for(const [u,T] of [[a,X],[b,Y]])if(Array.from({length:T.at(-1)+1},(_,j)=>j).filter(j=>prime(u+j)).join()!==T.join())throw Error("prime interval");
}
```

Compare the [unit three-gate span-60 theorem](https://github.com/eliottcassidy2000/math/blob/bdd18546a8a787c9739e170cd3115e5604a660a3/research/gauss-gilbreath-three-gate-collision-sharp-span-sixty.md), the [different side-two triangle](https://github.com/eliottcassidy2000/abstract-structures/blob/8a92f857982d4bc23061fa9af1a36eb5887cbd58/abstract-concepts/gilbreath-side-two-syndrome-triangle-sharp-span-54.md), and [higher-precision gate chains](https://github.com/eliottcassidy2000/math/blob/67ff52470dd860d5fb887764d829d7685113dc98/research/weil-gilbreath-one-site-all-precision-gate-chains.md). The thresholds are about interior responses and apices, not the prime-2 wall.
