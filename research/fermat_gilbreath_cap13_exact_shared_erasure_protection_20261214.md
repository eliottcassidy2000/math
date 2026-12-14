# Cap-13 one-hot Gilbreath cones: exact protection against shared optional erasures

Keep the mandatory tests 3,5,7,11,19 intact. The other primes all see the same hidden set of at most k endpoint slots. No gaps are removed from the fold: the erasure applies only to the optional residue tests. As in the [ordinary cap-13 classification](https://github.com/eliottcassidy2000/math/blob/e30ba8a46a9a2ec6c197341467c2c71d8aaa8061/research/fermat_gilbreath_one_hot_cap13_depth43_20261214.md), normalized gap digits are at most 13, with at most one digit at least 4.

The exact first guaranteed binary depths with no protected slots are **44, 46, 48** for k=1,2,3 respectively. With all optional primes allowed, the exact numbers of protected endpoint slots needed are:

| Depth | One erasure | Two erasures | Three erasures |
|---:|---:|---:|---:|
| 43 | 8 | 23 | 31 |
| 44 | 0 | 8 | 20 |
| 45 | 0 | 2 | 12 |
| 46 | 0 | 0 | 4 |
| 47 | 0 | 0 | 4 |
| 48 | 0 | 0 | 0 |

At depth 43, the eight compulsory slots for one erasure are 0,1,18,19,25,26,43,44, where 0 is the left endpoint. One may protect 26 slots using only optional prime 13, or use 13 and 17 with just these eight slots. No larger bank can avoid any of the eight. At depth 44, the one-erasure frontier for one/two/three optional tests is 8/2/0 (the best two tests are 13 and 23). The finite theory does not assert prime realization of the sharp failure words.

## Exact method

For a bad word that passes the five mandatory tests, consider each optional prime that vetoes it. An erasure defeats that veto if and only if it contains one entire residue class of endpoint slots for that prime. Pick one class from each vetoing prime and take their union. Keep every union of size at most k. These unions, across all scanned bad words, are the erasure sets that protection must hit. Ignoring optional primes that did not originally veto is legitimate: erasing cannot create a veto. The all-optional bank requires only the primes that actually occur in a veto set at that depth. At depth at most 48 there are at most 50 endpoints, so no prime greater than 47 can veto.

Use the unique nonbinary parent walk from the ordinary cap proof to enumerate. In the selector, discard any edge that contains a smaller edge, force all singleton vertices and remove their incident edges. The remaining search chooses one edge and branches on protecting each of its slots. A greedily selected disjoint edge family is a valid lower bound for pruning. The displayed solutions are therefore exact minima, not merely covers. Failure at a preceding depth implies failure at all lower depths by restricting both an apex cone and the same hidden-endpoint set to a bad parent repeatedly. This cannot introduce any new residue exhaustion.

Last failure witnesses before no-protection cooling (hexadecimal c=12,d=13):
- k=1, depth 43: `223210122021312321013212223210120210d0212021`, hide offset slot 18, vetoes 13,17.
- k=2, depth 45: `10132122321312313132122322123210d0212310122310`, hide slots 42,44, vetoes 13,17.
- k=3, depth 47: `010132101232131231313212220221232101c21232122310`, hide slots 11,44,46, vetoes 13,17,23.

This extends the [cap-11 and cap-12 optional-erasure model](https://github.com/eliottcassidy2000/math/commit/05d4b5793aa02365fd28a23dd7a819922da633a9) and [its two-/three-erasure refinements](https://github.com/eliottcassidy2000/math/commit/6615aa797888a55fe2fd167e6513044919b0759c).

## Exhaustive replay (Node.js)

```js
"use strict";
function actual(w){
 let x=[...w].map(x=>parseInt(x,16)), s=[0];for(const d of x)s.push(1+d+s.at(-1));
 while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));
 return [x[0], [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53].filter(p=>new Set(s.map(a=>a%p)).size===p)];
}
function scan(H,K,D,P,onHit=()=>{}){
 const W=D+1, side=()=>Array.from({length:W+1},()=>new Uint8Array(W+1)),L=side(),R=side();
 const M=Array.from({length:W+1},()=>new Int32Array(P.length)),E=Array.from({length:W+1},()=>new Uint8Array(P.length)),mask=P.map(p=>(1<<p)-1);
 const hist=new Uint32Array(W);let visits=0;
 function dfs(w,txt,hot){
 visits++;hist[w-1]++;if(w>=44)onHit(txt);
 if(w===W)return;
 for(let g=0;g<=H;g++){
  const h=hot+Number(g>=4);if(h>K)continue;
  for(let dir=0;dir<2;dir++){
   if(dir&&w<5)continue;
   const de=dir?L:R, other=dir?R:L, t=de[w+1],src=de[w];t[0]=g;
   for(let j=0;j<w;j++)t[j+1]=Math.abs(t[j]-src[j]);
   if(w>=4&&(t[w]<2||(dir&&t[w-1]>=2)))continue;
   let ok=true;
   for(let j=0;j<P.length;j++){
    const p=P[j],s=(g+1)%p,e=(E[w][j]+s)%p,b=M[w][j];
    const m=dir?((((b<<s)|(b>>>(p-s)))&mask[j])|1):(b|(1<<e));
    if(m===mask[j]){ok=false;break;}
    E[w+1][j]=e;M[w+1][j]=m;
   }
   if(!ok)continue;
   other[w+1].set(other[w].subarray(0,w));other[w+1][w]=t[w];
   dfs(w+1,dir?g.toString(16)+txt:txt+g.toString(16),h);
  }
 }
 }
 for(let g=0;g<=H;g++){
 L[1][0]=R[1][0]=g;
 for(let j=0;j<P.length;j++){const e=(g+1)%P[j];M[1][j]=1|(1<<e);E[1][j]=e;}
 dfs(1,g.toString(16),Number(g>=4));
 }
 return {visits,hist:[...hist]};
}

const P=[3,5,7,11,19], R={};
scan(13,1,48,P,w=>{
 const d=w.length-1;
 const ps=actual(w)[1],s=[0];for(const g of w)s.push(s.at(-1)+parseInt(g,16)+1);
 const U={};
 for(const p of ps){
   const c=new Uint8Array(p);for(const i of s)c[i%p]++;
   U[p]=s.reduce((m,i,j)=>c[i%p]===1?m|(1n<<BigInt(j)):m,0n);
 }
 if(!R[d])R[d]=[];
 R[d].push({w,ps,U:Object.fromEntries(ps.map(p=>[p,String(U[p])]))});
});
const data=R;

function addclass(w,P,K){
 const S=[0];for(const q of w)S.push(S.at(-1)+parseInt(q,16)+1);
 const D=P.map(p=>{let a=Array(p).fill(0n);for(let i=0;i<S.length;i++)a[S[i]%p]|=1n<<BigInt(i);if(a.includes(0n))return null;return a.filter(m=>pc(m)<=K);}).filter(x=>x!==null).sort((a,b)=>a.length-b.length);
 if(!D.length)return [0n];let A=[0n];
 for(let arr of D){let B=new Set();for(let a of A)for(let  u of arr){let x=a|u;if(pc(x)<=K)B.add(x)}A=[...B];if(!A.length)break;}return A;
}
function pc(a){let j=0;while(a){a&=a-1n;j++}return j}
function slots(a){let z=[],j=0;while(a){if(a&1n)z.push(j);a>>=1n;j++;}return z}
function opt(A){
 A=[...new Set(A)].sort((a,b)=>pc(a)-pc(b));if(A[0]===0n)return null;
 let small=[];for(let e of A)if(!small.some(f=>(f&e)===f))small.push(e);
 let mandatory=small.filter(x=>pc(x)===1).reduce((a,b)=>a|b,0n);
 small=small.filter(x=>(x&mandatory)===0n);
 function cover(U){let rem=U.slice(),z=0n;while(rem.length){let cnt=new Map();for(let a of rem)for(let y of slots(a))cnt.set(y,(cnt.get(y)||0)+1);let it=[...cnt].sort((a,b)=>b[1]-a[1])[0][0],bit=1n<<BigInt(it);z|=bit;rem=rem.filter(a=>!(a&bit));}return z;}
 let B=cover(small), b=pc(B),calls=0;
 function dfs(U,r,n){
  calls++;if(!U.length){if(n<b){b=n;B=r}return}
  let tight=0n,l=0;
  for(const e of U)if(!(e&tight)){tight|=e;l++;}
  if(n+l>=b)return;
  let counts=new Map();for(const e of U)for(const q of slots(e))counts.set(q,(counts.get(q)||0)+1);
  let e=U[0],weight=-1;for(const z of U){if(pc(z)>pc(U[0]))break;let s=slots(z).reduce((x,j)=>x+counts.get(j),0);if(s>weight){weight=s;e=z;}}
  for(const k of slots(e).sort((x,y)=>counts.get(y)-counts.get(x))){const t=1n<<BigInt(k);dfs(U.filter(q=>!(q&t)),r|t,n+1);}
 }
 dfs(small,0n,0);
 return {n:pc(mandatory)+b,slots:slots(mandatory|B),mandatory:slots(mandatory),reduced:small.length,edges:A.length,calls};
}
const result={};
for(const [d,W] of Object.entries(data)){
 const P=[...new Set(W.flatMap(w=>w.ps))].sort((a,b)=>a-b);const R={P};
 for(let K of [1,2,3]){
  let U=[],x=null;
  for(let w of W){let a=addclass(w.w,P,K);if(a.length&&x===null)x=[w.w,slots(a[0]),w.ps];U.push(...a)}
  R[K]={x,...opt(U)};
 }
 result[d]=R;
}
console.log(JSON.stringify(result));
```
