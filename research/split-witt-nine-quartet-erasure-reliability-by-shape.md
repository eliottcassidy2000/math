# The three optimal nine-quartet banks have different erasure reliability

**FINITE-EXACT at six marks, for named local split-tree recovery, p>=7.** Start from the [three nine-read shapes at distance three](https://github.com/eliottcassidy2000/abstract-structures/blob/7cb17130193a6f82caba4b4b24c5d6778fd7db82/abstract-concepts/split-witt-six-mark-optimal-bank-orbits.md). As there, draw an omitted report as its complementary pair. Every shape corrects one wrong report. But when reports are instead independently erased with probability q in (0,1), the **two triangles** strictly beat both other shapes. The complete census of erasure subsets on which no uniform decoder exists is:

| Omitted graph | 0–2 erased | 3 erased | 4 erased | 5 erased | 6 erased | 7 erased | 8 erased | 9 erased |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Hexagon | 0 | 7 | 54 | 126 | 84 | 36 | 9 | 1 |
| Two triangles | 0 | 6 | 54 | 126 | 84 | 36 | 9 | 1 |
| Pentagon with a leaf | 0 | 8 | 54 | 126 | 84 | 36 | 9 | 1 |

Thus the failure probabilities differ *only* in the q³(1−q)⁶ coefficient. A uniformly selected triple of erased reports leaves 78 decodable survivor sets out of 84 for two triangles, versus 77 for a hexagon and 76 for a pentagon with a leaf. At four uniformly selected erasures all three leave 72 decodable sets out of 126. This is a per-mask **uniform** recovery statement, not an average over a prior on trees, and it does not address combined random lies and erasures.

## Certificates and the extra hexagon failure

As in [Cauchy's clean-bank replay](https://github.com/eliottcassidy2000/absolute-shtuka/blob/99b01df608dd22d427ad579336103be39c5c1613/sources/split-witt-six-mark-clean-and-erasure-optimal-banks.md), each successful pattern is certified by rank nine modulo 101, which implies injectivity over the rationals modulo the six vertex gauges. Each unsuccessful pattern has an explicit collision among the 1,311 actual rooted split trees with depths 1 and 2. The two tests agree on all 3·512 survivor sets. A rank deficit alone is not used to claim noninjectivity on the trees.

On a nine-bank, six of the seven hexagon triple failures are already witnessed by isolated pairs. The extra failure for omitted cycle 0,1,2,3,4,5,0 is the alternating split {0,2,4}|{1,3,5}: in the kept bank it changes only the three reports whose complementary pairs are 03,14,25. Those are the diameter pairs of the omitted hexagon. Erasing them makes that split indistinguishable from the star. The two-triangle and pendant-pentagon minima have only isolated-pair support types at three erasures. The comparison therefore separates equally good worst-case banks and shows a cost of requiring decomposition into three disjoint clean matching menus.

## Replay

Uses lexicographic complementary-pair indices. The rank and realizability setup is the same as Cauchy's cited replay; all-subset histograms and witnesses are the new comparisons.

```js
const es=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)es.push((1<<i)|(1<<j));
const Q=es.map(f=>Array.from({length:6},(_,i)=>i).filter(i=>!(f>>i&1)));
const basis=Q.map(([a,b,c,d])=>[[[a,c],[b,d],[a,b],[c,d]],[[a,d],[b,c],[a,b],[c,d]]].map(r=>{const A=Array(15).fill(0);r.forEach(([i,j],k)=>A[es.indexOf((1<<i)|(1<<j))]=k<2?1:100);return A;}));
const inverse=[0];for(let z=1;z<101;z++)for(let w=1;w<101;w++)if(z*w%101===1){inverse[z]=w;break;}
const rank=(M)=>{const B=[];for(let s=0;s<15;s++)if(M>>s&1)for(const R of basis[s]){const a=[...R];for(let j=0;j<15;j++)if(a[j]){const b=B[j];if(!b){B[j]=a.map(x=>x*inverse[a[j]]%101);break;}const k=a[j];for(let i=j;i<15;i++)a[i]=(a[i]-k*b[i]+10100)%101;}}return B.filter(Boolean).length;};
const pop=new Uint8Array(1<<15), rk=new Uint8Array(1<<15);
for(let M=1;M<pop.length;M++)pop[M]=pop[M>>1]+(M&1),rk[M]=rank(M);

const S=Array.from({length:31},(_,v)=>v).filter(v=>pop[v]>=2&&pop[v]<=4);
const sy=S.map(s=>Q.map(q=>{const z=q.map(i=>(s>>i)&1);if(z.reduce((a,b)=>a+b)!==2)return 0;
return z[0]===z[1]?1:z[0]===z[2]?2:3;}));
const data=[],trees=[];
function gen(first,T,B) {data.push(B);trees.push(T);for(let i=first;i<S.length;i++)if(T.every(a=>!(a&S[i])||(a&S[i])===a||(a&S[i])===S[i]))for(let len=1;len<=2;len++)gen(i+1,[...T,S[i]],B.map((x,j)=>sy[i][j]?((sy[i][j]<<3)+(x&7)+len):x));}
gen(0,[],Array(15).fill(0));
const injective=(M)=>{const inds=Q.map((_,i)=>i).filter(i=>M>>i&1),seen=new Set();for(const B of data){const sig=inds.reduce((v,i)=>v*32+B[i],0);if(seen.has(sig))return false;seen.add(sig);}return true;};
const reps=[[1,2,3,6,7,8,10,11,13],[2,3,4,6,7,8,9,10,11],[1,2,6,7,8,10,11,13,14]];
const results=[];
for(const K of reps){
 let hist=Array(10).fill(0),witnesses=[];
 let M=K.reduce((x,i)=>x|(1<<i),0);
 for(let S=M;;S=(S-1)&M){
  let ok=injective(S),k=9-pop[S];if(ok!==(rk[S]===9))throw Error("certificate mismatch");
  if(!ok){hist[k]++;
   if(k===3){let seen=new Map(),W;
    const used=K.filter(i=>S>>i&1),lost=K.filter(i=>!(S>>i&1));
    for(let j=0;j<data.length;j++){let sig=used.reduce((x,i)=>32*x+data[j][i],0);if(seen.has(sig)){W=[trees[seen.get(sig)],trees[j]];break;}seen.set(sig,j);}
    witnesses.push({lost,W});
   }
  }if(!S)break;
 }
 results.push({hist,witnesses});
}
if(results.map(r=>r.hist.join(',')).join(';')!==
'0,0,0,7,54,126,84,36,9,1;0,0,0,6,54,126,84,36,9,1;0,0,0,8,54,126,84,36,9,1')throw Error('histogram');
console.log(results);
```

This is a finite split-tree register result, not cross-prime gluing.
