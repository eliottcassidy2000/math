# Mixing the two 34-cell readings saves a multiplication step

The [two intrinsic 55|34 cuts](https://github.com/eliottcassidy2000/math/commit/11744507d7024ef8ab8db401c9858fc00a09264f) have the same cardinalities but different compositional strength. Work in the same 2047-element multiplicative syndrome group as the [whole-cell convolution](https://github.com/eliottcassidy2000/math/commit/44c943d697937ec68cc8a9f3627c168d9731475e). Let T denote the 55 transitive triples, Q the 55 nonsquare-charge supports, and U=S\T, N=S\Q the two 34-element complements.

| Reader | Two identical factors reach | Three identical factors reach | Four identical factors reach |
|--|--:|--:|--:|
| T | 1035 | 2047 | 2047 |
| Q | 1111 | 2047 | 2047 |
| U | 485 | 1959 | 2047 |
| N | 474 | 1860 | 2047 |

But **both U²N and UN² reach all 2047**, with at least two representations with the factors in these prescribed slots at each target. Thus neither compressed 34-side suffices in three steps by itself; using one factor in the other chart recovers every target. Even after four steps N alone has a unique witness at the identity: 1·1·1·1. This makes the comparison robust to looking only at total product coverage and shows why a global witness can improve when two inequivalent readings are mixed.

## Exact replay

Use the mul and pw routines with the specified modulus from the whole-cell replay and include this continuation; no numerical approximation is used.
```js
const ap=Array.from({length:23},(_,i)=>pw(2,i));
const logs=new Map(Array.from({length:2047},(_,i)=>[pw(3,i),i]));
const squares=new Set(Array.from({length:11},(_,i)=>(i+1)**2%23));
const T=[],Q=[],U=[],N=[];
function visit(next,s,v){
 if(s.length&&s.reduce((a,b)=>a+b,0)%23===0){
   const x=logs.get(v);
   const arc=s.length===3?s.map((i,j)=>squares.has((s[(j+1)%3]-i+23)%23)):[];
   const transitive=arc.length===3&&!arc.every(a=>a===arc[0]);
   const charge=15*ap.indexOf(pw(v,89))%23;
   (transitive?T:U).push(x);
   (charge&&!squares.has(charge)?Q:N).push(x);
 }
 if(s.length<3)for(let i=next;i<23;i++)visit(i+1,[...s,i],v^ap[i]);
}
visit(0,[],0);
const A={T,Q,U,N};
function counts(word){
 let x=Array(2047).fill(0);x[0]=1;
 for(const j of word){
   const y=Array(2047).fill(0);
   for(let i=0;i<2047;i++)if(x[i])for(const v of A[j])y[(i+v)%2047]+=x[i];
   x=y;
 }
 return x;
}
const expected={T:[1035,2047,2047],Q:[1111,2047,2047],U:[485,1959,2047],N:[474,1860,2047]};
for(const [key,v] of Object.entries(expected))
 for(let i=0;i<3;i++)if(counts(key.repeat(i+2)).filter(Boolean).length!==v[i])throw Error(key);
for(const w of ["UUN","UNN"])if(Math.min(...counts(w))!==2)throw Error(w);
const last=counts("NNNN");
if(last[0]!==1||last.filter(x=>x===1).length!==1)throw Error("identity");
```

This proves the finite coverage claim. It does not turn the binary syndrome field into independent arithmetic charts at unlimited depths, or supply an absolute-shtuka height estimate.
