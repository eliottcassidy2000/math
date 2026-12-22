# Complete depth-five fixed-left-wall fiber spectrum through width 33

[Euclid's all-depth single-hole theorem](https://github.com/eliottcassidy2000/math/blob/b0be1b4439602c04375b7dded9180a52de70463c/research/euclid-rule30-wall-full-fiber-width-and-universal-near-maximal-hole.md) excludes 4^k−1. [Lagrange independently finds 254 and 1022 at sharp widths 29 and 33](https://github.com/eliottcassidy2000/math/blob/291fefa8b4805e139d2bb3cea58a579e515937b3/research/lagrange-rule30-depth-four-five-near-full-fibers-defect-pruning.md). An independent subset calculation gives the *whole* depth-five spectrum: **all counts 0 through 1022, and 1024, occur by width 33**. The only count first appearing at width 33 is 1022; 1003 is the only one first appearing at width 32. At depth four the width-29 word with mass 254 is **unique**. All statements concern finite strips with the left wall zero at every layer.

## Why preimage sets, rather than full distributions, suffice

Use Euclid's *physical* staggered initialization (each terminal guess supplies its two output bits to the lower register before the common scan starts). Its histogram over the free registers is I. On the finite set S of stack states, each scan bit y defines a deterministic transition G_y. For a candidate scan word, start from accepting set {0} at the left wall and apply inverse images under G_y, processing the word from its last scanned bit backwards. The resulting subset A of S contains exactly the initialized states that would finish at the wall if that word were scanned. The number of physical prehistories is Σ_{s∈A}I(s), not |A|. Thus a deterministic automaton on subsets suffices; distinct words reaching the same subset can share its enumeration node without ever conflating actual terminal guesses.

Breadth-first search of the two inverse-image edges from {0} gives exact first widths: each subset is visited at its shortest word length, and evaluation of I on it is independent of how it was reached. For depth four the graph closes at 36,988 subsets. The number of shortest paths to an accepting subset is accumulated on all edges from distance j to j+1; one shortest path in total has mass 254. At depth five it is sufficient to stop at the first mass-1022 evaluation: 293,321 nodes have been evaluated at that point, 365,345 discovered, and all 1,024 allowed counts have appeared. We do not claim the depth-five automaton is exhausted.

The histogram of how many *distinct fiber sizes first appear* at widths 0 through 33 (width 0 included as the empty strip):

```
[1,0,2,1,2,2,2,2,6,7,6,11,15,17,28,41,47,48,64,85,89,95,88,82,69,80,54,32,23,16,4,3,1,1]
```

Counts whose first width is at least 30: width 30: 950,997,1019,1021; width 31: 979,1006,1011; width 32: 1003; width 33: 1022. These are first appearances, not numbers of distinct words. The inverse-set closure at depth four independently matches the observed spectrum; at depth five the sole excluded value comes from Euclid's theorem, not a capped scan.

## Exact replay

Run each block separately. The depth-five block uses byte lookup tables for the inverse images and initialization weights, not a sample of physical words.

```js

function reverse(k,cap) {
 const N=4**k, G=(y,s)=>((y^+(s!==0))<<1)|(s>>1), masks=[0,1].map(y=>Array(N).fill(0n)),init=Array(N).fill(0);
 for(let u=0;u<N;u++){let pref=[],s=0;
  for(let j=0;j<k;j++){let a=u>>(2*j)&3,e=[a&1,a>>1];for(let b of pref){a=G(b,a);e.push(a>>1)}pref=e;s|=a<<(2*j);}init[s]++;
  for(let y=0;y<2;y++){let a=y,t=0;for(let j=0;j<k;j++){let b=G(a,u>>(2*j)&3);t|=b<<(2*j);a=b>>1;}masks[y][t]|=1n<<BigInt(u);}
 }
 const ix=Array.from({length:N},(_,i)=>[1n<<BigInt(i),i]), idx=new Map(ix), full=(1n<<BigInt(N))-1n;
 const S=[1n], h=new Map([[1n,0]]), P=[-1],B=[-1],vals=new Set(), w=[], dist=[0],num=[1n],hits=[];
 for(let a=0;a<S.length;a++){
  let o=S[a], val=0;for(const [bit,i] of ix)if(o&bit)val+=init[i];
  vals.add(val);
  if(val===N-2){hits.push(a);if(!w.length)for(let z=a;P[z]>=0;z=P[z])w.push(B[z]);}
  for(let y=0;y<2;y++){let t=0n, v=o;while(v){let b=v&(-v);v^=b;t|=masks[y][idx.get(b)];}if(!h.has(t)){h.set(t,S.length);S.push(t);P.push(a);B.push(y);dist.push(dist[a]+1);num.push(num[a]);}else {const i=h.get(t);if(dist[i]===dist[a]+1)num[i]+=num[a];}}
  if(S.length>cap)return {k,size:S.length,val:[...vals],cap,word:w.join("")};
 }
 const min=hits.length?Math.min(...hits.map(i=>dist[i])):null;return {k,size:S.length,val:[...vals].sort((a,b)=>a-b),word:w.join(""),min,accepting:hits.length,shortestStates:hits.filter(i=>dist[i]===min).length,shortestWords:hits.filter(i=>dist[i]===min).reduce((s,i)=>s+num[i],0n).toString()};
}
const x=reverse(4,400000);
if(x.size!==36988||x.min!==29||x.shortestWords!=="1"||x.val.length!==256||x.val.includes(255))throw Error("depth4");
console.log(x.word);

```

```js

function depth5(){
const k=5,N=4**k,G=(y,s)=>((y^+(s!==0))<<1)|(s>>1),I=Array(N).fill(0), V=[0,1].map(()=>Array(N).fill(0n));
for(let u=0;u<N;u++){let pref=[],s=0;
 for(let j=0;j<k;j++){let a=u>>(2*j)&3,e=[a&1,a>>1];for(let b of pref){a=G(b,a);e.push(a>>1)}pref=e;s|=a<<(2*j);}I[s]++;
 for(let y=0;y<2;y++){let a=y,t=0;for(let j=0;j<k;j++){let b=G(a,u>>(2*j)&3);t|=b<<(2*j);a=b>>1;}V[y][t]|=1n<<BigInt(u);}
}
const B=Array.from({length:N/8},(_,i)=>{
 const w=new Uint16Array(256),a=[0n],b=[0n];
 for(let x=1;x<256;x++){let z=x&(-x),j=31-Math.clz32(z)+8*i;w[x]=w[x-z]+I[j];a[x]=a[x-z]|V[0][j];b[x]=b[x-z]|V[1][j];}
 return [w,a,b];
});
const S=[1n],M=new Set(S),p=[-1],d=[0],y=[-1];let nr=0,seen=new Set(),first=Array(N+1).fill(null);
for(let i=0;i<S.length;i++){
 let v=S[i],t=0n,u=0n,w=0;for(let j=0;v>0n;j++,v>>=8n){const a=Number(v&255n);w+=B[j][0][a];t|=B[j][1][a];u|=B[j][2][a];}
 seen.add(w);if(first[w]===null)first[w]=d[i];if(w>=1022&&!nr)nr=d[i];if(w===1022){let s="";for(let h=i;h>0;h=p[h])s+=y[h];return {hit:true,w:s,seen:seen.size,total:S.length,at:i,first};}
 for(const [a,b] of [[t,0],[u,1]])if(!M.has(a)){M.add(a);S.push(a);p.push(i);d.push(d[i]+1);y.push(b);}
 if(S.length>=1100000)return {hit:false,seen:seen.size,total:S.length,depth:d[i],lookahead:nr};
}
return {hit:false,complete:true,total:S.length,seen:seen.size,lookahead:nr};

}
const out=depth5();
const h=Array(34).fill(0);let holes=[];
out.first.forEach((w,a)=>{if(w===null)holes.push(a);else h[w]++;});
if(!out.hit||out.seen!==1024||holes.join()!=="1023"||out.first[1003]!==32||out.first[1022]!==33||h[33]!==1)throw Error("depth5 spectrum");
console.log(out.w,h);

```

## Three archival mechanisms

- [Trefoil/winding marked Pell seam](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/trefoil_winding_square_blocks_planar_metric_pell_20261209.md): both candidate roots of an inverse quadratic still need the physical positivity and half-integral seam tests. Here an abstract allowed state still needs the *actual* initialized weights to count.
- [Six-symbol marked shell factorization](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/rainbow-six-symbol-marked-shell-factorization-and-triple-obstruction.md): equal pair profiles need not glue across a common labeled support; the subset observer retains all actual names before evaluating a cardinality.
- [Marked simplex rotation](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/marked_simplex_rotation_20261203/ROTATION.md): the exact stencil keeps signed marks even when the first aggregate moments agree. Here retaining the accepting set rather than just its current mass is what makes merging paths exact.

This does not address prediction or the Rule 30 center-column prizes.
