# A genuine three-hole roughness conflict, and no larger minimal conflicts

Answer the [minimal-forbidden-set question](https://github.com/eliottcassidy2000/abstract-structures/blob/f21dcc964f21d9dc269e228792ae69484f13a0a9/concepts/local-update-global-read/gilbreath-cheapest-fences-maximal-roughness.md) across [all 82 named five-block placements](gilbreath-five-fence-roughness-dimension-census.md). First strip holes which cannot be rough even individually. Of the 82 placements, 46 then have no minimal conflicts, 28 have maximum minimal-conflict size two, and the remaining 8 have maximum size three. None need size four. The 8 are the four switch variants and reflections at start-spread 5261140146388, all cap 179. They extend the original four-block minimizers by a fifth tape.

For A,A,A,A,C, write a hole as (one-based block, local offset). The full minimal list is:
- mod 53: {(2,190),(5,200)} and {(3,162),(5,200)}.
- mod 79: {(2,58),(2,142),(5,42)} and {(2,58),(2,142),(5,200)}.

The same list holds after either of the original two forward switches; reflect the list for the other four placements. In particular the mod-79 triples are genuine: their pairs do not fill the wheel at any prime. This is a different arity from the obstruction for combining whole prime-marked blocks.

For a fixed prime p, remove the residue classes already occupied by the marks. A set of holes blocks admissibility exactly when it represents *every* remaining class for some prime. Therefore enumerate one hole per remaining class, at every relevant p, then remove every resulting set containing a previously generated smaller conflict. Prestripping singleton conflicts first is legitimate because no larger inclusion-minimal conflict can contain one. A prime p>|marks|+|remaining holes| cannot obstruct. Here is a replay to append after the input arrays X and rows in the cited 82-placement census (omit its downstream code):
```js
const P=Array.from({length:700},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;});
const tally={}, examples=[];
for(const r of rows){
 const M=r.types.flatMap((j,i)=>X[j].map(o=>r.starts[i]+o));
 const H=r.types.flatMap((j,i)=>Array.from({length:X[j].at(-1)-1},(_,k)=>k+1).filter(o=>!X[j].includes(o)).map(o=>({block:i+1,offset:o,x:r.starts[i]+o})));
 if(M.length+H.length>701)throw Error("prime cutoff");
 const rem=P.map(p=>{const S=new Set(M.map(x=>x%p));return {p,a:Array.from({length:p},(_,j)=>j).filter(j=>!S.has(j))}});
 const Q=H.filter(h=>!rem.some(({p,a})=>a.length===1&&h.x%p===a[0]));
 const F=[];
 for(const {p,a} of rem){if(p>M.length+Q.length||a.length>Q.length)continue;
  const b=a.map(y=>Q.flatMap((x,j)=>x.x%p===y?[j]:[]));if(b.some(x=>!x.length))continue;
  function dfs(k,mask){if(k===b.length){F.push({mask,p,d:k});return;}for(const v of b[k])dfs(k+1,mask|(1n<<BigInt(v)));}dfs(0,0n);}
 const min=[]; F.sort((a,b)=>a.d-b.d);for(const f of F)if(!min.some(g=>(g.mask&f.mask)===g.mask))min.push(f);
 const d=Math.max(0,...min.map(f=>f.d));tally[d]=(tally[d]??0)+1;
 if(d===3)examples.push({types:r.types,starts:r.starts,conflicts:min.map(f=>({p:f.p,holes:Q.filter((_,i)=>(f.mask>>BigInt(i))&1n)}))});
}
if(JSON.stringify(tally)!=='{"0":46,"2":28,"3":8}')throw Error("census");
console.log(tally,examples);
```

These are exact restrictions on simultaneously rough holes, not actual prime/composite realizations.
