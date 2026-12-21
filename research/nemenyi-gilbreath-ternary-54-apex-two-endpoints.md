# The 54-site active ternary apex is an exact two-endpoint read

The [54-site all-active ternary cap](https://github.com/eliottcassidy2000/math/blob/fc3e5fb746363ec6db0430045b33dbe54a4ddb22/research/hadamard-gilbreath-ternary-54-all-relevant-primes-active.md) has a small exact fibre. At this width the four slope/address pairs modulo 255255 from the [active-through-17 enumeration](https://github.com/eliottcassidy2000/math/blob/949d3bc70cd33f8e9534dca9c4da599d5d03899e/research/nemenyi-gilbreath-three-shore-active-wheel-through-seventeen.md) allow four marked ternary tapes each. All 16 marked choices extend to every active prime through 53. They yield eight distinct literal third rows.

On this fibre the **apex is the XOR of the first and last third-row cells**. That is the unique pair of third-row addresses that determines it; no single cell does. Weight also determines it: weights 23 and 27 give apex one, and 24 and 28 give apex zero, with two distinct rows at each weight. The weight parity and endpoint read therefore agree on the whole fibre, not on arbitrary binary rows.

The eight distinct rows split 4–4 by apex. A different measure, uniform over marked (tape, full-wheel slope, full-wheel raw phase) triples, gives exact totals 57105335866733058240 at apex zero and 47707128736192567152 at apex one, or about **45.52% ones**. For each tape and base pair, the number of additional slope/phase lifts is a product: at a fresh p, each nonzero slope t contributes p minus the number of distinct residues t i+a_i. CRT combines these counts without an assumption about correlations of actual primes.

### Exact replay

The finite triangle search stores the last three labels and whether a 1 has occurred. A memoized suffix check prunes impossible branches; all branches remaining at width 54 are enumerated. The nine extra active primes are tested independently against each complete marked tape. All upper-ceiling completeness comes from the cited four-pair enumeration.

```js
const enumerate=(hits)=>{
const P=[3,5,7,11,13,17], more=[19,23,29,31,37,41,43,47,53], tab=[];
for(const [s,r] of hits){const A=Array.from({length:54},(_,i)=>[0,1,2].filter(a=>P.every(p=>(s*(r+i)+a)%p))), memo=new Map(), words=[];
function next(i,k,d){const y=k%27,a=y/9|0,b=y%9/3|0,c=y%3;
 let w=i<3?0:Math.abs(Math.abs(d-2*c+b)-Math.abs(c-2*b+a));return w>1?-1:3*(y%9)+d+((k>=27||w)?27:0);}
function viable(i,k){if(i===54)return k>=27;let id=54*i+k;if(!memo.has(id))memo.set(id,A[i].some(d=>{let v=next(i,k,d);return v>=0&&viable(i+1,v);}));return memo.get(id);}
function walk(i,k,z){if(i===54){words.push(z);return;}for(let d of A[i]){const v=next(i,k,d);if(v>=0&&viable(i+1,v))walk(i+1,v,z+d);}}
walk(0,0,"");
const out=words.map(z=>{let a=Array.from(z,Number),y=a.map((x,i)=>s*i+x);for(let j=0;j<3;j++)y=y.slice(1).map((x,i)=>Math.abs(x-y[i]));const row=y.join("");while(y.length>1)y=y.slice(1).map((x,i)=>x^y[i]);let counts=more.map(p=>{let q=0;for(let t=1;t<p;t++){const R=new Set(a.map((v,i)=>(t*i+v)%p));q+=p-R.size;}return q;});return {z,row,apex:y[0],counts};});
tab.push({s,r,out});}return tab;};
const x=enumerate([[44974,171247],[44974,74227],[210281,180975],[210281,83955]]);
if(x.some(t=>t.out.length!==4||t.out.some(a=>a.counts.some(c=>c===0))))throw Error("scope");
let S=[0n,0n],W={};
const R=[...new Map(x.flatMap(t=>t.out).map(z=>[z.row,z])).values()];
if(R.length!==8)throw Error("row count");
for(const z of x.flatMap(t=>t.out)){
 S[z.apex]+=z.counts.reduce((a,b)=>a*BigInt(b),1n);
 if(z.apex!==(Number(z.row[0])^Number(z.row[50])))throw Error("endpoint read");
}
for(const z of R){const w=z.row.split("1").length-1;
 if(z.apex!==w%2)throw Error("weight parity");W[w]=(W[w]??0)+1;}
if(JSON.stringify(W)!=='{"23":2,"24":2,"27":2,"28":2}')throw Error("weights");
const cuts=[];
for(let i=0;i<51;i++)for(let j=i;j<51;j++){const seen=new Map();
 if(R.every(z=>{const k=z.row[i]+z.row[j];if(seen.has(k)&&seen.get(k)!==z.apex)return false;seen.set(k,z.apex);return true;}))cuts.push([i,j]);}
if(JSON.stringify(cuts)!=="[[0,50]]"||S[0]!==57105335866733058240n||
 S[1]!==47707128736192567152n)throw Error("certificate");
```

These are wheel tapes and finite residue counts, not observed prime runs or results on the leading wall at prime 2.
