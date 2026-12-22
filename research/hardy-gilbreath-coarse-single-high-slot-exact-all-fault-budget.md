# Exact full fault frontier for the single high coarse-gap alias

[Littlewood's restricted cyclic-cut distance](https://github.com/eliottcassidy2000/math/blob/ebdc72437db277920d70d649ab414fb064ab19d3/research/littlewood-gilbreath-coarse-span-alias-cap-and-restricted-cut-distance.md) proves a ceiling-free lower bound ceil(Kd/2) for a cap-M+1 word with K ambiguous positions and exactly one high value (or one low value). Here is the complete sharp positive-distance frontier in the compressed menu of all physical intervals on positions 0,...,K, with trusted span and no rereads:

    1≤d≤K−1: exactly ceil(Kd/2) paid intervals.
    d=K: exactly binom(K+1,2)−1 paid intervals.
    d>K: impossible.

Any uniform modular interval report q≥2 suffices. This concerns full latent-word recovery at weight 1 or K−1; actual-prime apex-only recovery may have fewer distinguishable words. When known gaps intervene, extra named intervals can multiply physical compressed contacts; the upper construction still works, but the stated top endpoint refers to the literal minimal compressed menu.

## Adjacent-pair lower bound

A query interval separates exactly two cyclically adjacent singleton positions (or none if it reads the entire trusted span). There are K adjacent-pair tests around the circle, including the cut between positions K and 1. Distance d requires d separations at every such test, so at least ceil(Kd/2) queries. Equivalently, every prefix boundary must have degree≥d in the fused graph. For d=K every interior boundary must retain all its K incident physical reports; every non-span physical edge touches an interior boundary, proving the stronger top bill. Distance above K is impossible.

## Exact construction below the top

Use a graph on cyclic boundary vertices 0,...,K−1; realize each undirected edge by the physical interval between its two sorted representatives. It suffices for every proper cyclic interval of boundary vertices to have cut size at least d: those are exactly the cuts for pairs of high slots. In the graph below all edges remain distinct.
 
- A cyclic distance class s, 1≤s<K/2, has K edges. Its cut across a proper contiguous nonempty interval is even and positive (the interval has no nontrivial rotational stabilizer), hence ≥2.
- For d even use d/2 such classes.
- For d odd use floor(d/2) classes, reserving the longest distance m=floor(K/2). If K is even the m-class is a perfect antipodal matching. Every proper interval has the smaller shore of size≤m, which cannot contain both endpoints of an antipodal edge, so the cut gains at least one.
- If K is odd the m-class is a Hamilton cycle since gcd(m,2m+1)=1. Choose an edge cover of that cycle of size m+1. Again the smaller shore has at most m vertices, so no far edge can lie inside it. The cover contributes at least one crossing, independently of the other classes.

The even/odd totals are exactly ceil(Kd/2). At d=K the full physical non-span bank works by the full contracted graph's minimum degree/cut law: a smaller non-anchor interval cut with r interior vertices costs r(K+1−r)≥K after choosing its non-anchor shore.

## Replay

```js
function bank(K,d){
 let E=new Map;
 const add=(a,b)=>{if(a>b)[a,b]=[b,a];E.set(a+","+b,[a,b]);};
 if(d===K){for(let a=0;a<K;a++)for(let b=a+1;b<=K;b++)if(a!==0||b!==K)add(a,b);return [...E.values()];}
 const m=Math.floor(K/2),h=Math.floor(d/2);
 for(let s=1;s<=h;s++)for(let a=0;a<K;a++)add(a,(a+s)%K);
 if(d%2){
  if(K%2===0){for(let a=0;a<m;a++)add(a,a+m);}
  else{let w=Array.from({length:K},(_,i)=>i*m%K);for(let i=0;i<K-1;i+=2)add(w[i],w[i+1]);add(w[K-1],w[0]);}
 }
 return [...E.values()];
}
function test(){
 let checked=0;
 for(let K=2;K<=26;K++)for(let d=1;d<=K;d++){
  let E=bank(K,d),target=d===K?K*(K+1)/2-1:Math.ceil(K*d/2);
  if(E.length!==target)throw Error("size");
  let min=Infinity;
  for(let a=1;a<=K;a++)for(let b=a+1;b<=K;b++){
    let x=E.filter(([u,v])=>(u<a&&a<=v)!==(u<b&&b<=v)).length;
    min=Math.min(min,x);checked++;
  }
  if(min!==d)throw Error([K,d,min]);
 }return checked;
}
if(test()!==58500)throw Error("frontier checks");
```

No uniform prime-derived source of the coarse observations or leading-wall estimate is claimed.

## Three archive transfers
- [Fair consecutive cycle-necklace splits](https://github.com/eliottcassidy2000/math/blob/3af7a4e9f572cced0f85cd25b73284e7383777b2/01-canon/theorems/THM-4515-fair-consecutive-splits-of-cycle-necklaces-are-circulant.md): suggests pricing an interval by its two cyclic boundary transitions.
- [Petersen and Heawood anti-circulant Paley coordinates](https://github.com/eliottcassidy2000/math/blob/3af7a4e9f572cced0f85cd25b73284e7383777b2/01-canon/theorems/THM-4529-petersen-and-heawood-families-in-paley-coordinates-anti-circulant-all-odd-tournaments.md): supplies the comparison of opposite directions without collapsing a physical arc.
- [October circulant necklace bijection](https://github.com/eliottcassidy2000/math/blob/3af7a4e9f572cced0f85cd25b73284e7383777b2/05-knowledge/results/circulant_necklace_bijection_20261020/CIRCULANT_NECKLACE_BIJECTION.md): separates independent symmetric difference classes from the ordered observation word.
