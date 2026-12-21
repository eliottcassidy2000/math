# Ranked-wheel plus absolute guards reduce the eight-gap startup bank to thirteen

[Pure ranked wheel tests need sixteen](https://github.com/eliottcassidy2000/math/blob/31331848e4919a53ff2d310a9ac740d42034a129/research/nemenyi-gilbreath-eight-gap-minimum-timed-wheel.md); [pure named composite exclusions need thirty](https://github.com/eliottcassidy2000/math/blob/f8190270b757181a8fa5a8a5eb8622f37e0286eb/research/cauchy-gilbreath-eight-span-thirty-absolute-composite-guards.md). Price a single ranked test (slot j, odd prime q) as one predicate, and a predicate forbidding one named composite endpoint at any slot as one predicate. Whole-packet modular screens are not single predicates in this model. Then the exact uniform minimum is **13**, with just **three** optimum banks:
- Check divisibility by 3 at slots 1–7.
- Forbid 25, 35, 49, 65 and 77 at any slot.
- Also forbid exactly one of 115, 119 and 121.

The same three optimum banks hold whether the eighth endpoint is pinned or only bounded by the observed eight-gap span. This combines the global-value selection in [Hardy's whole-wheel hybrid](https://github.com/eliottcassidy2000/math/blob/963c2d0584b57ebcbb456f67106f9514ec81ee1e/research/hardy-gilbreath-eight-span-forced-wheel-primes.md) with per-slot divisibility; the global-wheel hybrid prices an entire repeated wheel as one rule, so its objective differs.

## Exact reduction

Only prefixes below 211 need checks, by the [corrected eight-span theorem](https://github.com/eliottcassidy2000/math/blob/6e8762a5682feaa6f4598ec7d5455e76dbbc1263/research/gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md). Enumerate those forty-five simplices using literal adjacent differences. For each unsafe tape, record all ranked and absolute predicates rejecting it. The greatest admissible endpoint is 251; every prime factor of an odd composite endpoint is at most 251/3, so the enumerated odd primes through 100 include every effective rank test. Checking the prime itself never rejects that endpoint. Both span conventions have respectively 707 and 706 inclusion-minimal clauses. A fixed bank is a hitting set. The exact branch picks one guard from an unhit clause, and a disjoint packing of remaining clauses bounds how many more guards are necessary. Equal-size banks are all retained.

```js
const z=new Uint8Array(2000),P=[];
for(let i=2;i*i<z.length;i++)if(!z[i])for(let j=i*i;j<z.length;j+=i)z[j]=1;
for(let i=3;i<z.length;i+=2)if(!z[i])P.push(i);
const masks=[new Set(),new Set()],count=[0,0],bad=[0,0];let E=[];const U=P.filter(p=>p<=100);
for(let n=0;n<=44;n++){
 if(n){let x=(P[n]-P[n-1])/2,v=[x];for(const y of E){x=Math.abs(x-y);v.push(x);}E=v;}
 const p=P[n],S=(P[n+8]-p)/2;
 const guard=Array.from({length:S+1},(_,i)=>[3,5,7].reduce((x,q,j)=>x|(+((p+2*i)!==q&&(p+2*i)%q===0)<<j),0));
 const path=[];const lanes=Array.from({length:9},(_,i)=>new Uint8Array(E.length+i));lanes[0].set(E);
 function visit(k,at,failed,mask){
  if(k===8){count[0]++;if(at===S)count[1]++;if(failed){
   let key=0n;for(let j=0;j<8;j++){let x=path[j];if(!z[x])continue;key|=1n<<BigInt(8*U.length+(x-1)/2);for(let l=0;l<U.length;l++)if(x%U[l]===0)key|=1n<<BigInt(j*U.length+l);}bad[0]++;masks[0].add(key);if(at===S){bad[1]++;masks[1].add(key);}
  }return;}
  for(let x=at+1;x<=S-(7-k);x++){
   path[k]=p+2*x;let v=x-at;lanes[k+1][0]=v;
   for(let i=0;i<lanes[k].length;i++){v=Math.abs(v-lanes[k][i]);lanes[k+1][i+1]=v;}
   visit(k+1,x,failed||v>1,mask|(guard[x]<<(3*k)));
  }
 }
 visit(0,0,false,0);
}
const pc=x=>{let a=0;for(;x;x&=x-1n)a++;return a;};
const cut=8*U.length;
function bit(i){return 1n<<BigInt(i);}
const common=Array.from({length:7},(_,i)=>bit(i*U.length)).reduce((x,y)=>x|y,0n)
  |[25,35,49,65,77].reduce((x,p)=>x|bit(cut+(p-1)/2),0n);
const expected=new Set([115,119,121].map(p=>common|bit(cut+(p-1)/2)));
function solve(M){
 const A=[];
 for(const z of [...M].sort((x,y)=>pc(x)-pc(y)))if(!A.some(x=>(x&z)===x))A.push(z);
 const seen=new Set();let best=16,W=[];
 function dfs(s){
  const n=pc(s);if(n>best||seen.has(s))return;seen.add(s);
  const z=A.find(x=>!(x&s));
  if(z===undefined){if(n<best){best=n;W=[];}W.push(s);return;}
  let u=0n,L=0;
  for(const x of A)if(!(x&s)&&!(x&u)){u|=x;L++;}
  if(n+L>best)return;
  for(let x=z;x;x&=x-1n)dfs(s|(x&-x));
 }
 dfs(0n);
 if(best!==13||W.length!==3||W.some(s=>!expected.has(s)))throw Error("optimal banks");
 return A.length;
}
if(String(count)!=="10791826,3759961"||String(bad)!=="24702,14892"||
 String(masks.map(solve))!=="707,706")throw Error("census");
```

This concerns the finite startup of the supplied panel, not a proof of infinite prime-gap renewal.
