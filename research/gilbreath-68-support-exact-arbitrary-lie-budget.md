# Exact receipt-aware support recovery with any number of lies

[Hadamard's one-lie result](https://github.com/eliottcassidy2000/math/blob/4c16405c54981742c54444a21da0de9dee3ecf0f/research/hadamard-gilbreath-68-support-adaptive-wall-repair.md) comes from a two-coordinate quotient, not a peculiarity of single-lie search. For any integer t≥0, with repeated reads allowed, the exact worst-case number of adaptive reads of original positions for the support of gaps equal to 14 is:

| Known receipt depth | Adaptive reads | Fixed after seeing receipt |
|---:|---:|---:|
| 0 | 0 | 0 |
| 1–2 | 2t+1 | 2t+1 |
| 3–67 | 3t+2 | 4t+2 |

In the fixed column the read list may depend on the known receipt, but not on replies. A universal fixed bank chosen before receipt is a different problem. Both columns ask for the support only, not the full gap word.

## Exact quotient of the receipt

For each receipt, list its distinct supports as rows of a binary matrix and regard each original gap position as a column. Remove constant columns and identify complements (swap yes with no). The entire catalog has just four quotient types: a singleton, one comparison on two supports, two comparisons on a **three-corner L**, and two comparisons on the full **four-corner square**. There are no other query types on those supports. In particular the depth-67 receipts split as eight squares and two L's; the latter already attain the same bound. This is the [rooted comparison square rather than independent pair totals](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): only the two marked coordinates survive, and no parity query between them is available.

## Sharp adaptive strategy and adversary

On the square or L, read the first comparison repeatedly until one reply leads by t+1. This guarantees its value; if the losing reply appeared ℓ times, exactly ℓ lies have already been spent and the first phase used t+1+2ℓ reads. A simple majority of 2(t−ℓ)+1 reads on the second comparison finishes. Total: 3t+2. Complementary or duplicate positions can be replaced by any one original position of their own type.

For the lower bound it suffices to keep the L with candidates (0,0),(1,0),(0,1); the square contains it. Reply zero until one of the two comparisons has been read t+1 times. The other has then been queried b≤t times. Before that moment at least two candidates remain, and at the moment the two survivors differ only on the other comparison. Their spent lie counts are 0 and b. There is an adversary that keeps both consistent for another 2t−b queries of that comparison: give at most t replies of one type and at most t−b of the other. Any query of a position on which they agree can be answered truthfully and does not help distinguish them. Thus after 3t+1 total reads there can still be two survivors. The two-support lower bound similarly splits 2t replies into t of each type.

For a fixed receipt-aware list, each of the two comparisons must be read at least 2t+1 times, because the L contains a pair differing only on each comparison. Reading each that often suffices. This proves the fixed column without any search in t.

## Finite audit of the quotient, not of the lie budget

The earlier [68-gap wheel census](https://github.com/eliottcassidy2000/math/blob/5ecb5f70b6b26f0105dd3775693ba3566a4f0aa1/research/gilbreath-cap7-no-68-run-through-223e18.md) constructs the admissible named paths. Represent the CRT phase and span in half-gap units; the mapping to full units is injective. Canonicalize columns under permutations of the support rows and inversion of each query's reply convention. At each depth this leaves exactly the observed types. Neither the audit nor the adversary implies an actual consecutive-prime occurrence.

```js
const words=(()=>{
const M=4849845,P=[3,5,7,11,13,17,19],A=new Uint8Array(M);A.fill(1);
for(let p of P)for(let j=(p-1)/2;j<M;j+=p)A[j]=0;
const out=new Map(),D=new Int16Array(M),g=[1,3,5,7],other=[29,31,37,41,43,47,53,59,61,67];
for(const r of [3,8,14,19]){
 D.fill(-1);const E=[];
 for(let i=0,j=8,p=(8+r*M)%23;i<M;i++){
 if(A[j]&&p!==11){let b=-1;if(i>=7){b=Math.max(D[i-1],D[i-3],D[i-5],D[i-7]);}else{for(let h of g)if(i>=h)b=Math.max(b,D[i-h]);}D[i]=1+b;if(b===67)E.push(i);}
 if(++j===M)j=0;if(++p===23)p=0;
 }
 function bt(i,t){
 if(!D[i]){const w=t.slice().reverse().join(",");if(out.has(w))throw Error("duplicate normalized word");let x=0,p=[0];for(let h of t.slice().reverse())p.push(x+=h);
 if(other.some(b=>new Set(p.map(v=>v%b)).size===b))return;
 out.set(w,{start:i+8+r*M,p});return;}
 for(let h of g)if(i>=h&&D[i-h]===D[i]-1){t.push(h);bt(i-h,t);t.pop();}
 }
 for(let i of E)bt(i,[]);
}
if(out.size!==3904)throw Error(out.size);
return [...out.values()];
})();
const census=(()=>{
const perm=a=>a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>i!==j)).map(w=>[v,...w])):[[]];
const cache=new Map();let W=words.map(({start,p})=>{let row=p.slice(1).map((x,i)=>2*(x-p[i]));return {k:start+"|"+p.at(-1),row,m:row.reduce((a,x,i)=>x===14?a|1n<<BigInt(i):a,0n)};});
function typ(V){let key=V.map(String).sort().join();if(cache.has(key))return cache.get(key);let n=V.length,mask=(1<<n)-1,L=[];
 for(let i=0;i<68;i++){let m=V.reduce((a,x,j)=>a|Number(x>>BigInt(i)&1n)<<j,0);if(m&&m!==mask)L.push(m);}
 let k=perm(Array.from({length:n},(_,j)=>j)).map(p=>{const set=new Set(L.map(m=>{const t=p.reduce((a,j,i)=>a|((m>>j&1)<<i),0);return Math.min(t,t^mask);}));return [...set].sort((a,b)=>a-b).join(",");}).sort()[0];
 const a=n+":"+k;cache.set(key,a);return a;
}
const out=[];
for(let d=0;d<68;d++){const G=new Map(),H={}; for(const w of W){const key=w.k+"|"+w.row.join();if(!G.has(key))G.set(key,new Set());G.get(key).add(w.m);}
 for(const v of G.values()){const k=typ([...v]);H[k]=(H[k]||0)+1;}out.push(H);
 for(const w of W)w.row=w.row.slice(1).map((v,i)=>Math.abs(v-w.row[i]));}
return out;
})();
const kinds=[...new Set(census.flatMap(x=>Object.keys(x)))].sort().join("|");
if(kinds!=="1:|2:1|3:1,2|4:3,5"||
   Object.keys(census[0]).join()!=="1:"||
   census.slice(1,3).some(c=>!c["2:1"]||c["3:1,2"]||c["4:3,5"])||
   census.slice(3).some(c=>!c["3:1,2"]&&!c["4:3,5"])||
   census[67]["4:3,5"]!==8||census[67]["3:1,2"]!==2)throw Error("receipt quotient");
console.log(census);
```
