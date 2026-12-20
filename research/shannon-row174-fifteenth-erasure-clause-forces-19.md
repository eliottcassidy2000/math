# A fifteenth row174 erasure clause forces 19 in any globally optimal 20-test bank

At eight million half-gaps [Littlewood's fourteen clauses](https://github.com/eliottcassidy2000/math/blob/0ecf009aed6b7f972f6a0958b1302ee637799a24/research/littlewood-row174-one-erasure-twenty-test-lower.md) require at least 20 tests to survive erasure of any one selected prime test. At cardinality20 the fourteen-clause problem has exactly 720 possible banks without a ceiling restriction. This counts Euler's 60 minimum banks for the first 12 clauses, times three choices for the first new clause and four for the second. A new legal balanced edit changes half-gaps 6,957,883 and 6,957,885 by +2 and −2 respectively, retaining the two-value bands and final endpoint. Its factor set is {3,19,43,353,38453,49843}. The affected row174 has values 2,4,3,2 at starts 6957716,6957718,6957720,6957722. This is an actual bad wheel-compatible tape for any panel that misses double-hitting its factor set. Of the 720 old minimum banks, exactly 360 contain 19 and all contain 3. The other four factors do not occur in any old 20-bank. Consequently **19 is forced** at the globally optimal cardinality if it is attainable at all. With ceiling 6,943,751, the same reduction is from 540 to 270. The fifteen-clause lower problem still has cardinality 20; no full robust upper is implied.

A sparse comparison replay tested 5,976 candidate linked intervals in four collars around the old adjacent witnesses. Each edit is balanced and tests all affected cells by propagating only nonzero differences relative to the actual row; each old minimum bank survives a proposed edit until two different chosen factor tests are hit. The new clause excludes 360 banks simultaneously. For completeness, combining pairs of disjoint marked intervals within row174 causal reach in these same collars tests 421555 additional surviving-bank pairs without further eliminations; that is a limited local search, not a general saturation claim. The ordinary eight-prime optimum and the dense one-erasure theorem are separate.

```json
[{"i":6957883,"j":6957885,"d":2,"F":[3,19,43,353,38453,49843],"H":[[6957716,2],[6957718,4],[6957720,3],[6957722,2]],"eliminated":360,"remaining":360}]
```

## Reproduction
```js
const notify=console.log;
function eliminate20(N=8388608,D=174){
const limit=160000000,S=new Uint8Array((limit>>1)+1),P=new Int32Array(N+1);let z=0;for(let p=3;p<limit;p+=2)if(!S[p>>1]){if(p*p<limit)for(let k=p*p;k<limit;k+=2*p)S[k>>1]=1;P[z++]=p;if(z>N)break}
let old=[[3,13,71,7523],[5,23,181141],[3,6943751],[11,1893757],[61,341501],[5897,15887],[5,19,197233],[3,71,48871],[13,17,35381],[809,151007],[7,2003,8713],[3,11,3701969],[3,1709,6091,1156613],[3,163,359,1601,31228573]];
let forced=[3,5,6943751,11,1893757,61,341501,5897,15887,809,151007],pairs=A=>A.flatMap((x,i)=>A.slice(i+1).map(y=>[x,y])),banks=[];
for(let p of [23,181141])for(let q of [19,197233])for(let r of [71,48871])for(let a of pairs([13,17,35381]))for(let b of pairs([7,2003,8713]))for(let c of [1709,6091,1156613])for(let d of [163,359,1601,31228573]){let B=new Set([...forced,p,q,r,...a,...b,c,d]);if(B.size===20&&old.every(F=>F.filter(x=>B.has(x)).length>=2))banks.push([...B])}
let W=(1n<<BigInt(banks.length))-1n,active=W,mask=new Map,primes=[];for(let i=0;i<banks.length;i++)for(let p of banks[i])mask.set(p,(mask.get(p)??0n)|(1n<<BigInt(i)));for(let p=3;p*p<limit;p+=2)if(!S[p>>1])primes.push(p);
function factors(n){let out=[];for(let p of primes){if(p*p>n)break;if(n%p===0){out.push(p);while(n%p===0)n/=p}}if(n>1)out.push(n);return out}
function pop(x){let c=0;while(x){x&=x-1n;c++}return c}
const band=x=>x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);
let windows=[1319935,5417987,5850967,6957866],results=[],checked=0,hot=0;
for(let c of windows){let a=c-1000-D,b=c+1000+D,A=Array.from({length:b-a},(_,j)=>(P[a+j+1]-P[a+j])/2),R=[A];for(let d=1;d<=D;d++)R.push(R.at(-1).slice(0,-1).map((x,i)=>Math.abs(R.at(-1)[i]-R.at(-1)[i+1])));
function check(i,j,d){let M=new Map([[i,d],[j,-d]]);for(let k=1;k<=D&&M.size;k++){let z=new Map(),B=R[k-1],C=R[k];for(let v of M.keys())for(let u of [v-1,v])if(u>=0&&u<C.length&&!z.has(u)){let t=Math.abs(B[u]+(M.get(u)??0)-B[u+1]-(M.get(u+1)??0))-C[u];if(t)z.set(u,t)}M=z}return [...M].filter(([x,v])=>R[D][x]+v>1).map(([x,v])=>[a+x,R[D][x]+v]);}
let fs={};for(let d of [-2,2])fs[d]=Array.from({length:A.length+1},(_,i)=>{let n=P[a+i]+2*d,f=factors(n);return f.length===1&&f[0]===n?[]:f});
for(let d of [-2,2])for(let i=D;i<A.length-D;i++)if(band(A[i]+d)===band(A[i])&&A[i]+d>0){let F=new Set(),zero=active,one=0n;for(let j=i+1;j<Math.min(A.length-D,i+128);j++){for(let p of fs[d][j])if(!F.has(p)){F.add(p);let m=mask.get(p)??0n;one=(one&~m)|(zero&m);zero&=~m}let survivors=(zero|one)&active;if(!survivors)break;if(band(A[j]-d)!==band(A[j])||A[j]-d<=0)continue;checked++;let H=check(i,j,d);if(!H.length)continue;hot++;let rec={i:a+i,j:a+j,d,F:[...F].sort((a,b)=>a-b),H,eliminated:pop(survivors),remaining:pop(active&~survivors)};results.push(rec);active&=~survivors;notify(rec);if(!active)break}}
if(!active)break
}
return {banks:banks.length,checked,hot,results,remaining:banks.filter((_,i)=>active>>BigInt(i)&1n)}}
const r=eliminate20();
if(r.banks!==720||r.remaining.length!==360||r.hot!==1)throw Error(JSON.stringify(r));
```

The row propagation retains exactly the signed difference against the actual row instead of recomputing the unchanged triangle. The factor-clause ledger corresponds to the earlier independent signed-cut lifetime matching; the additional 19 is a numerical connection to the old mod-19 six-odd/six-even clock, not a proof relation.
