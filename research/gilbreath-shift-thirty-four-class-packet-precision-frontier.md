# Report count, modulus cap, and total CRT-packet precision are distinct

Continue the [four repair classes and direct-packet fault model](https://github.com/eliottcassidy2000/math/blob/eace18423e8b6a38f6dcfdd184043a8c1804a742/research/gilbreath-shift-thirty-four-class-robust-residue-packets.md) and [Euler's separate maximum-modulus caps](https://github.com/eliottcassidy2000/math/blob/3db13ba13d8a4f1dcb45275912ffa848ec5d8f0a/research/gilbreath-shift-thirty-four-class-direct-packet-sharp-modulus-caps.md). For a path of queried moduli m_i define its **total precision product** ∏ m_i, i.e. sum log₂(m_i) before individual codeword rounding. Charge every issued report, even if erased. Minimize the largest product over all answer/fault paths, at a budget of at most the stated number of direct reports. This is neither the number of reports nor the largest individual modulus.

| Lies | Erasures | Adaptive reports | Best worst-path product | Smallest cap attaining that product | Product if instead the cap is fixed more tightly |
|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 3 | 278,783 | 713 | 448,477 at cap 391 |
| 0 | 2 | 4 | 185,948,261 | 713 | 236,347,379 at cap 667 |
| 0 | 2 | 5 | 13,902,787 | 713 | 185,948,261 at cap 667 |
| 1 | 0 | 4 | 198,772,279 | 713 | same at Euler's minimum cap 713 |
| 1 | 1 | 5 | 169,155,209,429 | 851 | same at Euler's minimum cap 851 |

Two clean consequences. **With two erasures one extra report cuts the optimal cumulative product by a factor of about 13.375** at the same cap 713. Or it can reduce the cap to 667 while keeping the best four-report product. These are different uses of the extra report. **With one lie alone** both fixed and adaptive need four queries, yet fixed product 7,354,574,323 is **exactly 37 times** adaptive product. Fixed minima for (lies,erasures)=(0,1),(0,2),(1,1) are respectively 508,369 at three reports, 7,354,574,323 at four, and 89,144,795,369,083 at six. All costs are for the promised four-class model, not a certificate of primality.

The proof is exact minimax: for each state from the robust-read theorem, each next modulus contributes its integer factor times the maximum of its continuation values over all feasible reported answers and erasure branches. Then minimize over fresh moduli. A resolved state has suffix cost 1, and an unresolved state with no reports left has infinite cost. The ordinary-disjoint-noise caveat is unchanged: building packet replies from a cached prime report does not give independently faultable direct measurements. For fixed policies the minimum interclass report distances give the complete covering constraints, so a 21-item enumeration certifies their results. Cap comparisons need only adjacent available packet moduli. No floating-point comparison is used in the search.

```js
const P=[17,23,29,31,37,41];
const A=[[10,14,10,20,29,null],[10,14,10,16,33,null],[4,14,28,3,null,13],[10,2,10,20,null,19]];
const W=[];
for(let i=0;i<4;i++){
 const j=A[i].indexOf(null);
 for(const x of new Set(A.map(v=>v[j]??"*"))){const u=A[i].slice();u[j]=x;W.push({i,u});}
}
const X=P.flatMap((p,i)=>[[i],...P.slice(i+1).map((_,j)=>[i+j+1,i])]);
const Y=X.map(Q=>{const H={};W.forEach(({u},i)=>{const k=Q.map(q=>u[q]).join(",");H[k]=(H[k]??0)|(1<<i)});return [0,...Object.values(H)];});
function cost(W,X,Y,d,L,E,w){
const cls=[0,1,2,3].map(j=>W.reduce((a,b,i)=>a|(b.i===j?1<<i:0),0)),memo=new Map(),inf=10n**70n;
function g(S,U,t,e){
 const union=S.reduce((a,b)=>a|b,0);if(cls.some(c=>!(union&~c)))return 1n;if(!t)return inf;
 const key=[...S,U,t,e].join();if(memo.has(key))return memo.get(key);let best=inf;
 for(let j=0;j<X.length;j++)if(!(U>>j&1)){
   const add=U|1<<j,lim=(best-1n)/w[j];let z=e?g(S,add,t-1,e-1):1n;if(z>lim)continue;
   for(let q of Y[j]){
     const R=S.map((s,i)=>(s&q)|(i?S[i-1]&~q:0));if(R.every(x=>!x))continue;
     const y=g(R,add,t-1,e);if(y>z)z=y;if(z>lim)break;
   }
   if(z<=lim)best=w[j]*z;
 }
 memo.set(key,best);return best;
}
return g([(1<<W.length)-1,...Array(L).fill(0)],0,d,E).toString();
}
const weights=X.map(a=>a.reduce((s,i)=>s*P[i],1));
function get(l,e,d,c=10000){const I=weights.flatMap((w,i)=>w<=c?[i]:[]);
return cost(W,I.map(i=>X[i]),I.map(i=>Y[i]),d,l,e,I.map(i=>BigInt(weights[i])));}
const rows=[
 [0,1,3,"278783",713,697,391,"448477"],[0,2,4,"185948261",713,697,667,"236347379"],
 [0,2,5,"13902787",713,697,667,"185948261"],[1,0,4,"198772279",713,697,713,"198772279"],
 [1,1,5,"169155209429",851,713,851,"169155209429"]
];
for(const [l,e,d,r,c,prev,c0,r0] of rows){
 if(get(l,e,d)!==r||get(l,e,d,c)!==r||get(l,e,d,prev)===r||get(l,e,d,c0)!==r0)throw Error("table");
}
const diffs=[[31,37],[17,29,31],[23],[17,29,31],[23,31],[17,23,29,31,41]];
const hit=X.map(x=>diffs.map(y=>x.some(i=>y.includes(P[i]))?1:0));
function fixed(k,h){
 let best=10n**30n;const counts=Array(6).fill(0);
 function walk(j,k,w){
   if(w>=best)return;if(counts.every(x=>x>=h)){best=w;return;}
   if(k===0||j===X.length)return;
   walk(j+1,k,w);for(let i=0;i<6;i++)counts[i]+=hit[j][i];
   walk(j+1,k-1,w*BigInt(weights[j]));for(let i=0;i<6;i++)counts[i]-=hit[j][i];
 }
 walk(0,k,1n);return best.toString();
}
if(fixed(3,2)!=="508369"||fixed(4,3)!=="7354574323"||fixed(6,4)!=="89144795369083")throw Error("fixed");

```
