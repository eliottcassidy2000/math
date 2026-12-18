# Acyclic tight square-mark transport gives the Collatz budget 311/20

Use the [31/2 certificate](https://github.com/eliottcassidy2000/math/blob/dff3bfe394c442226797775198e4908c35ba39d0/research/collatz-square-mark-reset24-thirty-one-over-two.md), also independently reached by [Heraclitus](https://github.com/eliottcassidy2000/math/blob/55317052331808fbf010e76cffa4c8196263e182/research/heraclitus-collatz-square-mark-mod5-named-band-31-over-two.md). A stricter use of its potential yields **20(k+h)≥311m**. On [Banthia's stated inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md) fewer than **16.625%** of odd sites in a cycle can be square-marked.

Let the integral slack of an edge with cost n representing r marks be 2n−31r−(d_j−d_i). In the prior proof r=1 for a cheap or expensive singleton and r=2 for a redirection merging a length-12 gap with its forced successor. Every expensive singleton has positive integral slack (2·24−31=17, more than the range 16). A redirection can be tight only at cost 39, from potential −16 to 0, and only from exponent 2. Keep every such redirection regardless of residue: add a single auxiliary vertex, connected from all exponent-2 states of potential −16 by mark-weight 2 and to all states of potential 0 by weight 0. Cheap tight edges have weight 1.

The tight graph is acyclic on all **10,122 vertices**, with **709 tight cheap edges**. Its largest path weight is 9, and its largest path weight ending in the exponent-2 register is 5. Add the negative longest-path rank as a refinement of the potential. It increases the certified price even though no uniform decrease was available at every tight edge of the original graph. The exact proof below checks all inequalities, including the worst wildcard edges and the restricted-source deferred pair.

```js
// Run with graph(), check() from the 31/2 note.
const G=graph(24,[5,11,23]), d=check(G,31,2);
const A=G.N,out=Array.from({length:A+1},()=>[]), deg=new Int32Array(A+1);
const link=(i,j,w)=>{out[i].push([j,w]);deg[j]++;};
let count=0;
for(const [i,j,n] of G.E)if(d[j]-d[i]===2*n-31){link(i,j,1);count++;}
for(let i=0;i<1265;i++)if(d[i]===-16)link(i,A,2);
for(let j=0;j<A;j++)if(d[j]===0)link(A,j,0);
const q=[];for(let i=0;i<=A;i++)if(deg[i]===0)q.push(i);
const L=new Int32Array(A+1);
for(let k=0;k<q.length;k++)for(const [j,w] of out[q[k]]){
 L[j]=Math.max(L[j],L[q[k]]+w);
 if(--deg[j]===0)q.push(j);
}
if(count!==709||q.length!==10122||Math.max(...L)!==9)throw Error("tight digraph");
// The refined potential is 10d−L, not a fresh rounding of d.
for(const [i,j,n] of G.E)
 if((10*d[j]-L[j])-(10*d[i]-L[i])>20*n-311)throw Error("cheap");
// expensive goes from any state to any state.
let mn=Infinity,mx=-Infinity,lo2=Infinity;
for(let i=0;i<A;i++){
 const v=10*d[i]-L[i];
 mn=Math.min(mn,v);mx=Math.max(mx,v);
 if(i<1265)lo2=Math.min(lo2,v);
}
if(mx-mn>20*24-311||mx-lo2>20*39-2*311)throw Error("reset or deferred pair");
```

The refined price actually certified by this explicit check is 311/20. It combines the ordinary potential with a topological rank, charging each named comparison before forgetting its layer. The one-sided rank argument avoids the false inference that simply increasing the price in the old potential should work unchanged.
