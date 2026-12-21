# Seventeen-word secant readout: the exact one-error banks are cubic K6 graphs

For the [cap-six 8+9 primitive](https://github.com/eliottcassidy2000/math/blob/08eaa380bcbf318aeed4949a9b405e06a7871235/research/gilbreath-cap6-primitive17-eight-nine-k4-named-read-dictionary.md), replace Boolean memberships by exact interval lengths P_j−P_i. Each named secant is independently faultable and is read at most once. The three singleton early marks and the late K4 become a different graph: **all optimal one-wrong-report banks are the labelled 3-regular graphs on K6**, on the six moving endpoint indices {1,2,3,5,6,7}. There are **70** banks, each with **nine** reads.

For each moving endpoint there is a pair of words differing only there. Their secant difference support is the star at that endpoint, so every successful read graph has degree at least three at each of the six. This requires at least nine edges, with equality forcing all edges internal and each degree exactly three. For sufficiency, every other pair of words differs on at least five of the fifteen K6 secants (verified below). In fact each equality class of endpoint deviations in these other pairs has size at most four, or the pair is covered by a singleton star. For a partition of six vertices with no class larger than four, a cubic graph has at least three edges joining different classes: coarsen to a nontrivial two- or three-vertex cut (the complement counts as the other side). A two-vertex cut has at least four crossing edges and a three-vertex cut at least three. Thus every cubic graph works. This stronger cut argument also covers the pairs with more than five available separating secants.

Honest exact secants need **three** fixed or adaptive reads on all 17 words, and just **two** on either shore individually. These are exact integer answers, not claims about Boolean membership, shared endpoint errors, or a prime oracle.

```js
const W=["4336324635","4336326435","4336542435","4354324635","4354362435","4354542435","4534324635","4534362435","4534542435","6136324635","6136326435","6136362435","6136542435","6154362435","6316324635","6316326435","6316362435"];
const X=W.map(w=>{let s=0;return [0,...[...w].map(x=>s+=+x)];});
const V=[1,2,3,5,6,7],A=[];
for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++)A.push([V[i],V[j]]);
for(let u of V)if(!X.some((a,i)=>X.some((b,j)=>i!==j&&a[u]!==b[u]&&a.every((x,k)=>k===u||x===b[k]))))throw Error("star");
for(let i=0;i<X.length;i++)for(let j=0;j<i;j++){
 const C=new Map();
 for(let u of V){let z=X[i][u]-X[j][u];C.set(z,(C.get(z)||0)+1);}
 const y=Math.max(...C.values());if(y!==5&&y>4)throw Error("partition");
}
let count=0;
for(let m=0;m<1<<A.length;m++){
 let d=new Map(V.map(x=>[x,0]));
 for(let i=0;i<A.length;i++)if(m>>i&1)for(let j of A[i])d.set(j,d.get(j)+1);
 if([...d.values()].every(x=>x===3))count++;
}
if(count!==70)throw Error("regular count");
const Q=[];
for(let i=0;i<11;i++)for(let j=i+1;j<11;j++){
 const M=new Map();X.forEach((x,k)=>{let v=x[j]-x[i];M.set(v,(M.get(v)||0)|1<<k);});Q.push([...M.values()]);
}
let F=new Map([[0,0]]);
function opt(s){if(!(s&(s-1)))return 0;if(F.has(s))return F.get(s);
 let best=Infinity;for(let z of Q){let u=z.map(x=>x&s).filter(Boolean);if(u.length>1)best=Math.min(best,1+Math.max(...u.map(opt)));}F.set(s,best);return best;
}
if([opt(131071),opt(511),opt(131071^511)].join()!=="3,2,2")throw Error("adaptive");
let triples=0;
for(let i=0;i<Q.length;i++)for(let j=i+1;j<Q.length;j++){
 if(Q[i].every(a=>Q[j].every(b=>!((a&b)&((a&b)-1)))))throw Error("fixed two");
 for(let k=j+1;k<Q.length;k++)if(Q[i].every(a=>Q[j].every(b=>Q[k].every(c=>!((a&b&c)&((a&b&c)-1))))))triples++;
}
if(triples!==2)throw Error("fixed three");
```
