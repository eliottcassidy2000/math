# The 81 zero-defect singleton charts form a marked ternary affine code

This refines the [rank-230 singleton census](https://github.com/eliottcassidy2000/math/blob/bab44d3e82efb69997054adce9419d04b9c8b758/research/moore57-gewirtz-rank230-four-missing-pairs-census.md). The eight nine-slot cosets are affine copies of the normal nine-slot translation group N. In compatible coordinates the 81 charts are an affine 4-space over F3, not an arbitrary list. Two distinct charts agree in either zero or two cosets, never one or three. On the same side of the marked K(4,4), specifying any two slots fixes the chart uniquely. Across the two sides a pair of slots is either incompatible, or has exactly three completions. This is a local kernel result; it does not yet prove that two different Moore rows share specified coset coordinates.

For a same-half pair of cosets this turns shared strip information into a short exact test: agreement on two named sites on one shore forces equality everywhere, whereas any third shared coset forces equality without needing to know the shores. At a named cross-edge, one left slot and one right slot fix a one-dimensional affine fiber if compatible. Future cross-row applications must transport the coset labels, not merely match charts by arbitrary Hamming distance.

Exact replay: run the [rank-229 group replay](https://github.com/eliottcassidy2000/math/blob/031d6545898f8b871f18f5941fa9065c156fa64b/research/moore57-gewirtz-even-multiplicity-coset-defect-rank229.md), then the rank-230 census through singleton(0,[]) (before constructing the edge array), and append:
```js
const comp=(a,b)=>a.map(i=>b[i]);
const na=N[1], nb=N.find(g=>![key(id),key(na),key(comp(na,na))].includes(key(g)));
const pw=(g,x)=>x===0?id:x===1?g:comp(g,g);
const coords=cos.map(C=>C.map(v=>{
 for(let a=0;a<3;a++) for(let b=0;b<3;b++)
   if(key(comp(C[0],comp(pw(na,a),pw(nb,b))))===key(v))return [a,b];
 throw Error('coordinate');
}));
const cs=charts.map(t=>t.flatMap((v,i)=>coords[i][v]));
const base=cs[0],V=new Set(cs.map(t=>t.map((x,i)=>(x-base[i]+3)%3).join('')));
if(V.size!==81 || ![...V].every(a=>[...V].every(b=>
 V.has([...a].map((x,i)=>(+x+ +b[i])%3).join(''))))) throw Error('affine');
const distances={};
for(const a of charts)for(const b of charts){
 const d=a.filter((x,i)=>x!==b[i]).length; distances[d]=(distances[d]||0)+1;
}
if(distances[0]!==81||distances[6]!==2592||distances[8]!==3888)
 throw Error('distance');
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){
 const M=new Map;
 for(const s of charts){const k=s[i]+9*s[j];M.set(k,(M.get(k)||0)+1);}
 const expected=graph[i].includes(j)?3:1;
 if(M.size!==81/expected||[...M.values()].some(x=>x!==expected))
   throw Error('pair');
}
```

The same-side bijections also explain the agreement spectrum without a further census once verified: the 81-word affine space has 8 coordinate kernels, each with eight nonzero vectors. Every nonzero difference has at most one zero coordinate per shore. Since the counts of differences with two zeros and zero zeros already exhaust V (as checked above), no single-zero difference remains; that is the marked separation rule needed for a cross-row test.
