# The exact composite-clause dual of the 66-gap cap-seven catalog

For the alphabet {2,6,10,14}, [Hadamard's 66-gap census](https://github.com/eliottcassidy2000/math/blob/166e81797a53698203327e0b85a5ca968fc72dd9/research/hadamard-gilbreath-cap-seven-66-excluded-through-10e20.md) supplies 23,272 admissible words on 34 start phases. Keeping the split residue branches gives 23,592 phase-labelled words. [Weil's paired switches at length 68](https://github.com/eliottcassidy2000/math/blob/94c7865a67aedcd4d0ac80bd856a7926c11162f1/research/weil-gilbreath-cap-seven-68-core-switch-pairs-and-clauses.md) suggest replacing the explicit word list by tests on composite positions. At length 66 the full dual has a sharp **seven-mark** maximum, even after all compulsory singleton tests are retained.

For each phase, let I be the compulsory half-offsets; remove I from each word to obtain a family W of optional half-offset sets. An observed set C of certified composite optional positions rules out the phase's entire catalog iff it meets every member of W. Equivalently C must contain one of the inclusion-minimal hitting sets below. This is an exact equivalence for the *marked prime requirement*, not for adjacency. A catalog word containing no certified composite can still fail because an unlisted interloper is prime.

The complete size histogram of minimal optional composite certificates is **437 / 189 / 62 / 20 / 46 / 26** at sizes 2 through 7. Thus one- and two-mark tests alone cannot represent the full filter. For example, at start 105103049 modulo 223092870 the ordinary offsets **24, 42, 132, 230, 360, 468, 552** hit all 666 phase-labelled words. For each of the seven offsets there is a word hitting that seven-set there alone. Hence all seven are needed when those are the only available composite marks. This is a sharp statement about optional-mark information, not a claim that an actual integer realizes exactly that composite pattern.

|Prime start residue|Named words|Compulsory|2|3|4|5|6|7|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|11353957|1056|54|25|0|0|0|0|0|
|11353961|1056|54|25|0|0|0|0|0|
|35612363|2432|54|15|14|11|4|0|0|
|35612371|2432|54|15|14|11|4|0|0|
|35612377|416|58|9|2|0|0|0|0|
|35612383|512|58|9|0|0|0|0|0|
|35612387|512|58|9|0|0|0|0|0|
|50591603|58|61|6|0|2|0|0|0|
|50591617|145|60|6|2|2|0|0|0|
|50591621|145|60|6|2|2|0|0|0|
|84228701|1168|53|27|11|5|0|0|0|
|84228707|288|58|12|0|0|0|0|0|
|84228709|192|59|9|0|0|0|0|0|
|84228713|192|59|9|0|0|0|0|0|
|105103039|318|57|11|18|0|4|16|0|
|105103043|208|57|20|0|0|0|0|0|
|105103049|666|56|12|18|0|0|4|16|
|117989269|348|57|11|18|0|0|0|0|
|117989273|318|57|11|18|0|4|16|0|
|117989279|526|56|12|27|0|0|10|10|
|138863537|1216|53|27|11|1|0|0|0|
|138863551|288|58|12|0|0|0|0|0|
|138863561|336|58|10|2|0|0|0|0|
|172500689|58|61|6|0|2|0|0|0|
|172500697|116|60|7|0|2|0|0|0|
|172500701|116|60|7|0|2|0|0|0|
|172500703|29|62|5|0|2|0|0|0|
|172500707|29|62|5|0|2|0|0|0|
|187479907|2528|54|15|14|9|2|0|0|
|187479911|2528|54|15|14|9|2|0|0|
|187479917|416|58|9|2|0|0|0|0|
|187479931|832|57|10|2|0|0|0|0|
|211738313|1056|54|25|0|0|0|0|0|
|211738321|1056|54|25|0|0|0|0|0|

## Proof and replay

Use the [cap-seven wheel cut](https://github.com/eliottcassidy2000/math/blob/35414d9291b568f4ca8dde12603a9a72eb558a69/research/gauss-gilbreath-full-cap-seven-odd-alphabet-ceiling-68.md): the seven blocked positions split each base chamber, and lifting by 23 gives 23 fixed chambers. The phase maxima show that only ten chambers can support a 66-edge prefix. Trace **all** such paths, allowing a predecessor whenever its maximum depth is at least the number of edges still needed. Check admissibility modulo the remaining primes through 67; above 67 the 67 marks cannot fill a residue system. For actual starts above 23 the wheel exclusions are necessary exactly as used, since none of their marks equals a wheel prime.

The dual procedure begins with the singleton family containing the empty set. When a word is added, keep every previous minimal hitting set already meeting the word, and extend each missing one by one element of that word. Remove supersets. Every new hitting set contains a previous minimal one; if it did not yet meet the new word it contains one of the extensions. This proves the recursion preserves precisely the minimal certificates. Phase optional sets use at most 26 bit coordinates, so the bit masks are exact.

```js
const words=(()=>{
const M=4849845,P=[3,5,7,11,13,17,19],A=new Uint8Array(M);A.fill(1);
for(let p of P)for(let j=(p-1)/2;j<M;j+=p)A[j]=0;
const out=new Map(),D=new Int16Array(M),g=[1,3,5,7],other=[29,31,37,41,43,47,53,59,61,67];
for(const r of [1,3,5,8,10,12,14,17,19,21]){
 D.fill(-1);const E=[];
 for(let i=0,j=8,p=(8+r*M)%23;i<M;i++){
 if(A[j]&&p!==11){let b=-1;if(i>=7){b=Math.max(D[i-1],D[i-3],D[i-5],D[i-7]);}else{for(let h of g)if(i>=h)b=Math.max(b,D[i-h]);}D[i]=1+b;if(b>=65)E.push(i);}
 if(++j===M)j=0;if(++p===23)p=0;
 }
 function bt(i,t,d){
 if(!d){const w=(i+8+r*M)+":"+t.slice().reverse().join(",");let x=0,p=[0];for(let h of t.slice().reverse())p.push(x+=h);
 if(other.some(b=>new Set(p.map(v=>v%b)).size===b))return;
 out.set(w,{start:i+8+r*M,p});return;}
 for(let h of g)if(i>=h&&D[i-h]>=d-1){t.push(h);bt(i-h,t,d-1);t.pop();}
 }
 for(let i of E)bt(i,[],66);
}

return [...out.values()];
})();
const group={};for(const {start,p} of words)(group[start]??=[]).push(p);
const groups=Object.entries(group).map(([j,W])=>{const x=new Set(W[0]);for(const p of W){const z=new Set(p);for(const i of x)if(!z.has(i))x.delete(i);}
 return {j:+j,count:W.length,I:[...x],spans:[...new Set(W.map(p=>p.at(-1)))].sort((a,b)=>a-b)};
});

function dual(group,groups){
 const count=x=>{let t=0;while(x){x&=x-1;t++;}return t};
 return groups.map(({j,I})=>{
  const Z=group[j],U=[...new Set(Z.flat())].filter(x=>!I.includes(x)).sort((a,b)=>a-b);
  const W=[...new Set(Z.map(w=>w.reduce((m,x)=>{const k=U.indexOf(x);return k<0?m:m|(1<<k)},0)))];
  W.sort((a,b)=>count(a)-count(b)||a-b);
  let D=[0];
  for(const w of W){
   const F=new Set;
   for(let t of D)if(t&w)F.add(t);else for(let z=w;z;z&=z-1)F.add(t|(z&-z));
   const L=[...F].sort((a,b)=>count(a)-count(b)||a-b);D=[];
   for(const t of L)if(!D.some(s=>(s&t)===s))D.push(t);
  }
  let hist={};for(const x of D){const n=count(x);hist[n]=(hist[n]??0)+1;}
  return {j,U,hist, clauses:D.map(t=>U.filter((_,i)=>t&(1<<i)))};
 });
}
const D66=dual(group,groups);
const hist=[0,0,0,0,0,0,0,0];
for(const x of D66)for(const c of x.clauses)hist[c.length]++;
const distinct=new Set(words.map(w=>w.p.join(","))).size;
if(words.length!==23592||distinct!==23272||groups.length!==34||
   hist.slice(2).join()!=="437,189,62,20,46,26")throw Error("66 dual census");
const t=[12,21,66,115,180,234,276], WW=group[52551524];
if(!WW.every(w=>t.some(h=>w.includes(h)))||
   !t.every(h=>WW.some(w=>t.filter(k=>w.includes(k)).join()===String(h))))throw Error("sharp 7");
console.log(hist.slice(2));

```
