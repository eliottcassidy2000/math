# The ternary 54-site apex needs two separate fault budgets

The [fully active 54-site fibre](https://github.com/eliottcassidy2000/math/blob/f683fa3b3761a07f4d83542259da82254e6bc80a/research/nemenyi-gilbreath-ternary-54-apex-two-endpoints.md) has eight possible depth-three rows. Recover the apex bit by querying distinct physical cells at depth three or later, **excluding the apex itself**.

| Faults | Earliest feasible depth | Adaptive | Fixed |
|---|---:|---:|---:|
| None | 3 | 2 | 2 |
| One erasure | 4 | 3 | 4 |
| One lie | 5 | 5 | 6 |
| One lie and one erasure | 6 | 6 | 8 |
| Two lies | 7 | 8 | 10 |

All minima already hold at the earliest depth. Access to every pre-apex row, through depth 52, does not improve any budget.

In the ordered words in the replay, opposite-apex pairs (0,1) and (4,6) differ in exactly one physical cell each per pre-apex row, and those positions are disjoint at every depth. A fixed bank needs 2e+s+1 distinguishing cells from **each** set for e lies and s erasures, so needs at least 4e+2s+2. Either pair also blocks every adaptive strategy before depth 2e+s+3: if at most 2e+s distinguishing cells exist, an adversary can erase up to s and give sufficiently balanced wrong readings to retain both hypotheses. The two endpoint columns attain the fixed bound at the earliest depth in the table. For feedback, ask one endpoint until one answer has e+1 votes, then determine the other using the remaining budget; votes against the first bit's winner have already spent some lies.

The replay gives the matching adaptive lower bounds. A state retains candidates indexed by their spent lie count and stops as soon as the apex bit is determined. Otherwise it tests every available physical cut and requires all answer/erasure branches to win. Identical truth functions are grouped only by their available multiplicity.

```js
const W=[{"row":"110101010000010101011000111100110101010111110101010","apex":1},{"row":"110101010000010101011000111100110101010111110101011","apex":0},{"row":"110101010000010101011000111100110101010000010101010","apex":1},{"row":"110101010000010101011000111100110101010000010101011","apex":0},{"row":"110101010000010101011001111000110101010000010101011","apex":0},{"row":"110101011111010101011001111000110101010000010101011","apex":0},{"row":"010101010000010101011001111000110101010000010101011","apex":1},{"row":"010101011111010101011001111000110101010000010101011","apex":1}];
const solve=(D,E,S)=>{
const T=W, target=T.reduce((a,b,i)=>a+(b.apex<<i),0),U=255,other=target^255,rows=T.map(t=>{let q=[Array.from(t.row,Number)];while(q.at(-1).length>1)q.push(q.at(-1).slice(1).map((v,j)=>v^q.at(-1)[j]));return q;});let C=new Map();for(let d=0;d<=D-3;d++)for(let i=0;i<51-d;i++){let m=rows.reduce((s,x,j)=>s+(x[d][i]<<j),0);m=Math.min(m,U^m);if(!m)continue;const a=C.get(m)??[];a.push([d+3,i+1]);C.set(m,a);}
const masks=[...C.keys()], c=masks.map(m=>C.get(m).length), pairs=[];for(let i=0;i<8;i++)for(let j=0;j<i;j++)if((target>>i^target>>j)&1)pairs.push([i,j]);
const d=2*E+S+1;let fixed=null;
let cov=masks.map(m=>pairs.map(([i,j])=>(m>>i^m>>j)&1));const suff=cov.map((_,i)=>pairs.map((_,j)=>cov.slice(i).some(q=>q[j])));
function sub(i,b,q,diff){if(diff.every(x=>x>=d)){fixed=b;return;}if(i===masks.length||q===0||diff.some((x,j)=>x+q<d||(x<d&&!suff[i][j])))return;
for(let t=0;t<=Math.min(c[i],q)&&!fixed;t++)sub(i+1,[...b,t],q-t,diff.map((x,j)=>x+t*cov[i][j]));}
for(let q=d;q<=10&&!fixed;q++)sub(0,[],q,pairs.map(()=>0));
let adaptive=null;for(let t=1;t<=10;t++){const memo=new Map();function go(st,c,t,s){const u=st.reduce((a,b)=>a|b,0);if(!(u&target)||!(u&other))return 0;if(t<=s)return null;const key=[st,c,t,s].join("/");if(memo.has(key))return memo.get(key);for(let i=0;i<c.length;i++)if(c[i]){const n=[...c];n[i]--;const m=masks[i];let y=[],z=[];for(let j=0;j<=E;j++){y[j]=(st[j]&m)|((st[j-1]??0)&(U^m));z[j]=(st[j]&(U^m))|((st[j-1]??0)&m);}const a=go(y,n,t-1,s);if(a===null)continue;const b=go(z,n,t-1,s);if(b===null)continue;const e=s?go(st,n,t-1,s-1):0;if(e===null)continue;const o=[m,a,b,e];memo.set(key,o);return o;}memo.set(key,null);return null;}const o=go([U,...Array(E).fill(0)],c.map(v=>Math.min(v,t)),t,S);if(o!==null){adaptive=[t,o];break;}}
return {fixed:fixed?.reduce((a,b)=>a+b,0),bank:fixed?.map((v,i)=>[masks[i],v]).filter(x=>x[1]),adaptive};};
let rows=W.map(x=>Array.from(x.row,Number));
for(let d=3;d<=52;d++){
 const L=rows[0].map((_,i)=>i).filter(i=>rows[0][i]!==rows[1][i]);
 const R=rows[0].map((_,i)=>i).filter(i=>rows[4][i]!==rows[6][i]);
 if(L.length!==1||R.length!==1||L[0]===R[0])throw Error("disjoint cuts");
 rows=rows.map(q=>q.slice(1).map((x,i)=>x^q[i]));
}
for(const [e,s,d,a,f] of [[0,0,3,2,2],[0,1,4,3,4],[1,0,5,5,6],[1,1,6,6,8],[2,0,7,8,10]]){
 for(const D of [d,52]){const z=solve(D,e,s);
 if(z.adaptive?.[0]!==a||z.fixed!==f)throw Error("budget");}
}
```

This is a finite wheel-language result, not a read budget for arbitrary consecutive primes.
