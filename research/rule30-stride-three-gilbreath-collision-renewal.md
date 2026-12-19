# Stride-three Rule 30 collision language is a two-branch renewal

Use the [two filtered row comparison](https://github.com/eliottcassidy2000/math/blob/838dae40b01bd30505a72ef5643bdb8c98fbf4d5/research/rule30-two-filtered-rows-reconstruction-at-all-strides.md) with P=1+S and stride three. Under a Haar fair initial row, the probability of a complement collision on N specified consecutive second-row checks is Θ((λ/2)^N), where λ≈1.1938590638 is the unique root >1 of λ^5−λ²−1=0. This drops from the [stride-two Fibonacci growth constant](https://github.com/eliottcassidy2000/math/blob/2254d44e66766f51ce816f9de3020ac28540d388/research/rule30-stride-two-gilbreath-collision-fibonacci.md), so the collision rate is not monotone in stride.

Each check reads eight input bits. Make a directed graph on the 128 seven-bit windows, with a permitted edge when the eight-bit word and its complement give equal filtered outputs after three steps. Its only recurrent components besides one branching component are the two constant loops and the alternating 2-cycle. The branching component has 14 vertices. Its two branch vertices are 54 and 73 (decimal seven-bit encodings); each has a length-three return to itself and a length-five path to the other. Their respective continuations are
```
54: [109,91,54] and [108,89,50,100,73]
73: [18,36,73] and [19,38,77,27,54].
```
The components and these paths follow from the finite replay below. At a branch vertex, there is one internal continuation of length three and one of length five, so assigning each branch weight 1 and a corridor position with ℓ steps to its next branch weight λ^(−ℓ) gives a positive eigenvector at λ, since λ^(−3)+λ^(−5)=1. Hence the number of internal paths of length N is bounded above and below by constant multiples of λ^N (compare the all-ones vector with this eigenvector). All other recurrent components have spectral radius 1; the branching component is the only component at λ. The finite adjacency matrix is block triangular by components, so λ has no nontrivial Jordan block (the branching component is irreducible, with simple Perron root). Thus the same upper order holds for all paths, including transient parts. Each path corresponds to one out of 2^(N+7) equally likely windows. This is a random-row collision count, not a stationary-center theorem.

```js
function read(a){
 for(let t=0;t<3;t++)a=a.slice(1,-1).map((v,j)=>a[j]^(v|a[j+2]));
 return a[0]^a[1];
}
const G=Array.from({length:128},()=>[]);
for(let u=0;u<128;u++)for(let b=0;b<2;b++){
 const w=2*u+b,a=Array.from({length:8},(_,i)=>(w>>(7-i))&1);
 if(read(a)===read(a.map(x=>1-x)))G[u].push(w%128);
}
function reach(u){
 const a=[u],s=new Set(a);
 for(const v of a)for(const w of G[v])if(!s.has(w)){s.add(w);a.push(w);}
 return s;
}
const R=G.map((_,i)=>reach(i)),seen=new Set(),C=[];
for(let i=0;i<128;i++)if(!seen.has(i)){
 const L=[...R[i]].filter(j=>R[j].has(i)).sort((a,b)=>a-b);
 L.forEach(j=>seen.add(j));
 if(L.length>1||G[i].includes(i))C.push(L);
}
if(C.map(L=>L.join(",")).join(";")!=="0;18,19,27,36,38,50,54,73,77,89,91,100,108,109;42,85;127")throw Error(C);
const S=new Set(C[1]),H=u=>G[u].filter(v=>S.has(v));
const piv=[...S].filter(u=>H(u).length>1);
if(piv.join()!=="54,73")throw Error(piv);
const exits=piv.map(u=>H(u).map(v=>{
 const p=[v];while(!piv.includes(v)){v=H(v)[0];p.push(v);}return p.join(",");
}).sort().join("|")).join(";");
if(exits!=="108,89,50,100,73|109,91,54;18,36,73|19,38,77,27,54")throw Error(exits);
```
