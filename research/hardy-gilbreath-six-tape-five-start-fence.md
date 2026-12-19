# Five-start fence for all six oriented Gilbreath frontier tapes

At **2,500,000,000,000** start-to-start separation, no five strictly ordered starts on the six-tape alphabet A,B,C,a,b,c pass all five four-block wheel tests. This includes mixtures with the span-294 tape and its reflection, the old-only alphabet, and the new-only alphabet. Exactly **274** four-block configurations pass the complete wheel within that span. The four-block output is nonempty; for example the nearest mixed quadruple in [Hadamard's scan](https://github.com/eliottcassidy2000/math/blob/ae9d716773406cdbea59182b58d98dfc6cded47d/research/hadamard-gilbreath-mixed-four-way-obstruction.md) is one of its entries. Thus the packing maximum here is four in the wheel model, not four attained by actual primes.

## Join on four-block witnesses, not just on pairwise feasibility

Start from [Weil's mixed tape arrays and pair CRT replay](https://github.com/eliottcassidy2000/math/blob/368ac42cbf0ee989283d9a1e1cafa7f90cff1189/research/weil-gilbreath-mixed-span-frontier-prime-wheel-hypergraph.md). In its first JavaScript block replace `length:140` by `length:234`, change cap to 2500000000000, and keep the code through `adj`, stopping before `const events=`. The exact oriented pair count is 4282. The prime window is complete: five tapes have at most 235 marked positions, so no prime larger than 233 can be filled. Overlapping windows still have to agree literally; all such conditions are inherited from the pair relations.

Build the exact four-window set, with each entry translated to its own first start. When adding a fifth window to a four-window entry, all four other deletions must be in that same set after translation. This is a necessary test because a subset cannot fill a prime wheel if its parent does not; if the test passes it then makes sense to check the five-block union. In the stated range that final test is never reached. The same logic shows that above starting prime 233 any five actual windows of these named types have first-to-last start separation greater than 2.5 trillion. This uses necessary marked-prime restrictions only, with no hypothesis on guards for intervening composites.

Append this replay inside a function with the retained source code:
```js
const S=adj.map(a=>new Set(a));
const L=X.map((_,i)=>X.flatMap((_,j)=>adj[6*i+j].map(h=>[j,h])).sort((a,b)=>a[1]-b[1]));
const bad=z=>P.filter((p,t)=>z.reduce((m,[j,h])=>m|H[t][j][h%p],0n)===F[t]);
const C=new Set(), D=[];function key(z){return z.map(([j,h])=>j+":"+(h-z[0][1])).join("/");}
function rec(z,a){
 for(let u=0;u<a.length;u++){const v=a[u],q=[...z,v];if(q.length>=3&&bad(q).length)continue;
  if(q.length===4){C.add(key(q));D.push(q);continue;}
  rec(q,a.slice(u+1).filter(([j,h])=>h>v[1]&&S[6*v[0]+j].has(h-v[1])));
 }
}
for(let i=0;i<6;i++)rec([[i,0]],L[i]);
let count=0,m=[Infinity,Infinity],w=[[],[]];
for(const z of D)for(const v of L[z[0][0]]){
 if(v[1]<=z[3][1]||!z.slice(1).every(([j,h])=>S[6*j+v[0]].has(v[1]-h)))continue;
 const q=z.concat([v]);if(z.some((_,k)=>!C.has(key(q.filter((_,i)=>i!==k)))))continue;
 count++;const g=bad(q),j=+(g.length>0);
 if(v[1]<=m[j]){if(v[1]<m[j]){m[j]=v[1];w[j]=[]}w[j].push([q,g]);}
}
if (adj.reduce((a,b)=>a+b.length,0)!==4282 || C.size!==274 || count!==0)
 throw Error("five-start fence");
```

This extends the mixed four-block question by testing compatibility of *all* four-window witnesses, rather than tracking component primes or requiring one arbitrary prime fence. It does not change the old-only result through eight trillion in [Erdős's four-block packing](https://github.com/eliottcassidy2000/math/blob/ff510edc624e3a79f2e5e0836c9b549cb85273c5/research/erdos-gilbreath-four-block-packing-and-five-block-fence.md).
