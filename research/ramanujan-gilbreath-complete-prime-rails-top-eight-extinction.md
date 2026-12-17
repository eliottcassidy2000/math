# Complete prime reset rails from (2,3) go extinct even with eight endpoint choices

The [top-two analysis](https://github.com/eliottcassidy2000/math/blob/87ae6c2cc8816c12776228255429aea377a71304/research/gilbreath-top-two-reset-rails-eventually-periodic-and-composite.md) used eventual periodicity. Allow the K largest odd endpoints `q=S+1−2e`, with 0≤e<K, and keep only strict prime appends that preserve the *whole* next reset interval. Starting at (2,3), here is the exact extinction census without imposing periodicity.

| K | Maximum number of appends after (2,3) | Number of longest rails | One terminal prime |
|---:|---:|---:|---:|
| 2 | 4 | 1 | 19 |
| 3 | 6 | 1 | 59 |
| 4 | 10 | 2 | 773 |
| 5 | 15 | 1 | 9461 |
| 6 | 24 | 1 | 1824371 |
| 7 | 30 | 3 | 10690123 |
| 8 | 34 | 3 | 151684301 |

At K=8 the frontier peaks at 9,779, then goes empty after the 34th append. The empty frontier proves no longer rail exists in this model, not merely no longer one up to a chosen prime bound. The actual consecutive-prime path leaves the top-eight model at **59→61**, deficit index 14. It passes the ordinary completeness test there; it just chooses outside the restricted band.

For K=3, if only the *current apex* must equal one and the new edge can be incomplete, the longest rails instead make **seven** appends and end at 101, 103 or 131. This separate test is a concrete example of the difference between retaining a complete interval and retaining a successful endpoint.

## Proof and replay

Write x for the old even right-edge values, divided by two and listed wall outward, excluding both the last source prime and the apex one. On input e, the new outermost entry is `y_m=1+sum(x)−e`. Require this positive for a strict append; it determines the new prime candidate p+2y_m. Reflect back by `y_i=|y_(i+1)−x_i|`. The new wall height is `|2y_0−1|`; the whole interval is complete exactly when this equals one and each new even entry satisfies `y_i≤1+sum_{j<i}y_j`. This is the [exact right-edge reset test](https://github.com/eliottcassidy2000/math/blob/43638b134e9e41a14c90efe0dca22bc103bb4148/research/gilbreath-terminal-reset-necessity-and-last-height-three-hole.md). Recursion tries every allowed e and stops only when an entire frontier goes empty. Small prime divisors and modular witnesses accelerate rejection; accepted candidates are checked by exact trial division. The range is checked for exact integer arithmetic.

The [Fermat rail](https://github.com/eliottcassidy2000/math/blob/b89f2d716ac9724100114a019500e7e29ade3f49/research/ramanujan-gilbreath-top-reset-pascal-fermat-rail.md) is an all-length algebraic obstruction at K=1. The census here permits prime subsequences, so even their extra freedom cannot rescue a fixed bank of the top eight from this seed. It does not show an obstruction for wider bands or for the unrestricted next prime, and does not prove Gilbreath.

```js

const cache=new Map;
const small=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
function good(p){
 if(!Number.isSafeInteger(p)||p<2)throw Error("arithmetic range "+p);
 if(cache.has(p))return cache.get(p);
 for(const d of small)if(p%d===0)return p===d;
 const N=BigInt(p);let d=N-1n,s=0;while(!(d&1n)){d>>=1n;s++;}
 for(const a of [2n,7n,61n]){
  let x=a%N,r=1n,z=d;while(z){if(z&1n)r=r*x%N;x=x*x%N;z>>=1n;}
  if(r===1n||r===N-1n)continue;let ok=false;for(let j=1;j<s;j++){r=r*r%N;if(r===N-1n){ok=true;break;}}
  if(!ok)return false;
 }
 for(let i=101;i*i<=p;i+=2)if(p%i===0)return false;
 cache.set(p,true);return true;
}
function nxt(x,e,req){const y=Array(x.length+1);y[x.length]=1+x.reduce((a,b)=>a+b,0)-e;if(y.at(-1)<=0)return null;for(let i=x.length-1;i>=0;i--)y[i]=Math.abs(y[i+1]-x[i]);let s=1;for(const u of y){if(req&&u>s)return null;s+=u;}if(y[0]>1)return null;return y;}
function run(k,req,N=30){let Q=[{p:[2,3],x:[],w:[]}],count=[1],old=Q;
 for(let d=0;d<N&&Q.length;d++){old=Q;Q=Q.flatMap(({p,x,w})=>Array.from({length:k},(_,e)=>{const y=nxt(x,e,req),q=y&&p.at(-1)+2*y.at(-1);return y&&good(q)?{p:p.concat(q),x:y,w:w.concat(e)}:null;}).filter(Boolean));count.push(Q.length);if(Q.length>10000)break;}
 return {stats:count,w:old.slice(0,3),open:Q.length};
}

const table=[[2,4,1,19],[3,6,1,59],[4,10,2,773],[5,15,1,9461],[6,24,1,1824371],[7,30,3,10690123],[8,34,3,151684301]];
for(const [k,n,w,p] of table){
 const A=run(k,true,44);
 if(A.open||A.stats.length-2!==n||A.stats.at(-2)!==w||A.w[0].p.at(-1)!==p)throw Error("complete frontier "+k);
}
const B=run(3,false,20);
if(B.open||B.stats.length-2!==7||String(B.w.map(x=>x.p.at(-1)).sort((a,b)=>a-b))!=="101,103,131")throw Error("height-only frontier");
let X=[],p=3,first=null;
for(let q=5;q<=61;q+=2)if(good(q)){
 const e=1+X.reduce((s,x)=>s+x,0)-(q-p)/2;
 if(e>=8&&!first)first=[p,q,e];
 X=nxt(X,e,true);if(!X)throw Error("actual early prefix");
 p=q;
}
if(String(first)!=="59,61,14")throw Error("actual exit");

```
