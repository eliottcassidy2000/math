# The cap-291 extremal words are absent through 10^23

The [complete all-wheel census](https://github.com/eliottcassidy2000/math/blob/cf0efc0b43d95fc8e8c164f6c3f8d1b3b03ab14b/research/gilbreath-cap291-all-wheel-96-and-finite-prime-exclusion.md) gives six 96-half-gap words. None can occur even as a list of prime endpoints with starting prime above 1103 and at most 10^23: every such start has a forced composite endpoint, witnessed by a prime at most 1103. The direct consecutive-prime check below covers smaller odd starting primes where an endpoint could equal a sieve prime. Consequently every high alternating plateau at cap at most 291 starting at an odd prime at most 10^23 has at most 95 half-gaps. Attainment of 95 is not asserted.

The sieve refines the CRT prefix until its modulus first exceeds 10^23. Keep all remaining primes as phase tests in the same physical starting residue. The counts of representatives above 1103 after just the selected CRT constraints, in traversal order, are
```
340185, 2781414, 2224876, 2782759, 2226007, 340619.
```
Every one fails a remaining phase test. In particular this is a height extension, not a claim that any of the six words has become inadmissible on the full wheel or that the prime-2 boundary is understood.

The replay includes the six words in normalized half-gaps (divide by three). For regenerating them instead of copying these inputs, use the linked full census and its `stats.words`.

```js
const pr=[], top=["1,6,59,64,11,16,69,64,11,16,69,74,21,26,79,74,21,16,69,74,21,26,79,84,31,36,89,84,31,26,79,84,31,36,89,94,41,36,89,84,31,26,79,84,31,26,79,74,21,26,79,84,31,26,79,84,31,36,89,84,31,26,79,74,21,26,79,84,31,26,79,74,21,16,69,64,11,6,59,54,1,6,59,64,11,6,59,64,11,6,59,64,11,16,69,64","1,6,59,64,11,16,69,64,11,16,69,74,21,26,79,74,21,16,69,74,21,26,79,84,31,36,89,84,31,26,79,84,31,36,89,94,41,36,89,84,31,26,79,84,31,26,79,74,21,26,79,84,31,26,79,84,31,36,89,84,31,26,79,74,21,26,79,84,31,26,79,74,21,16,69,64,11,6,59,54,1,6,59,64,11,6,59,64,11,6,59,64,11,6,59,64","1,6,59,64,11,16,69,64,11,16,69,74,21,26,79,74,21,16,69,74,21,26,79,84,31,36,89,84,31,26,79,84,31,36,89,94,41,36,89,84,31,26,79,84,31,26,79,74,21,26,79,84,31,26,79,84,31,36,89,84,31,26,79,74,21,26,79,84,31,26,79,74,21,16,69,64,11,6,59,54,1,6,59,64,11,6,59,64,11,6,59,64,11,6,59,54","64,59,6,11,64,59,6,11,64,59,6,11,64,59,6,1,54,59,6,11,64,69,16,21,74,79,26,31,84,79,26,21,74,79,26,31,84,89,36,31,84,79,26,31,84,79,26,21,74,79,26,31,84,79,26,31,84,89,36,41,94,89,36,31,84,79,26,31,84,89,36,31,84,79,26,21,74,69,16,21,74,79,26,21,74,69,16,11,64,69,16,11,64,59,6,1","54,59,6,11,64,59,6,11,64,59,6,11,64,59,6,1,54,59,6,11,64,69,16,21,74,79,26,31,84,79,26,21,74,79,26,31,84,89,36,31,84,79,26,31,84,79,26,21,74,79,26,31,84,79,26,31,84,89,36,41,94,89,36,31,84,79,26,31,84,89,36,31,84,79,26,21,74,69,16,21,74,79,26,21,74,69,16,11,64,69,16,11,64,59,6,1","64,69,16,11,64,59,6,11,64,59,6,11,64,59,6,1,54,59,6,11,64,69,16,21,74,79,26,31,84,79,26,21,74,79,26,31,84,89,36,31,84,79,26,31,84,79,26,21,74,79,26,31,84,79,26,31,84,89,36,41,94,89,36,31,84,79,26,31,84,89,36,31,84,79,26,21,74,69,16,21,74,79,26,21,74,69,16,11,64,69,16,11,64,59,6,1"];
for(let p=2;p<=1103;p++)if(pr.every(q=>p%q))pr.push(p);
const scores=[],B=10n**23n;
for(const word of top){
 const O=[0];for(const g of word.split(',').map(Number))O.push(O.at(-1)+6*g);
 const rows=pr.map(p=>[p,Array.from({length:p},(_,r)=>r).filter(r=>O.every(x=>(r+x)%p))]);
 const R=rows.slice().sort((a,b)=>a[1].length*b[0]-b[1].length*a[0]);
 const used=new Set(),st=[];let W=1n;
 for(const [p,S] of R){const q=BigInt(p),iv=Array.from({length:p},(_,i)=>i).find(i=>W*BigInt(i)%q===1n);used.add(p);
  st.push([q,W,Array.from({length:p},(_,r)=>S.map(t=>((t-r)*iv%p+p)%p).sort((a,b)=>a-b))]);
  W*=q;if(W>B)break;
 }
 const test=rows.filter(([p])=>!used.has(p)).map(([p,S])=>[BigInt(p),new Set(S)]);
 let count=0;
 function dfs(i,r){
  if(i===st.length){if(r<=1103n)return;count++;
   if(test.every(([p,S])=>S.has(Number(r%p))))throw Error('prime-wheel survivor '+r);return;}
  const [q,w,bank]=st[i];for(const k of bank[Number(r%q)]){const n=r+w*BigInt(k);if(n>B)break;dfs(i+1,n);}
 }
 dfs(0,0n);scores.push(count);
}

if(scores.join()!=='340185,2781414,2224876,2782759,2226007,340619')throw Error('counts');
const C=new Uint8Array(60000);for(let p=2;p*p<C.length;p++)if(!C[p])for(let k=p*p;k<C.length;k+=p)C[k]=1;
const odd=[];for(let p=3;p<C.length;p+=2)if(!C[p])odd.push(p);
for(let k=0;odd[k]<=1103;k++){
 const G=Array.from({length:96},(_,j)=>(odd[k+j+1]-odd[k+j])/2);
 const h=Math.max(...G),D=G.slice(1).map((g,j)=>Math.abs(g-G[j]));
 if(h<=291&&D.every((d,j)=>d===D[j%2])&&2*Math.abs(D[1]-D[0])>=h)throw Error('small prime survivor');
}

```
