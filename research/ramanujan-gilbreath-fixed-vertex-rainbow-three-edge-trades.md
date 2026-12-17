# Rainbow guard rewiring at fixed sites: the first trade is a three-edge hexagon

This is a different move from an [anchored one- or two-site relocation](https://github.com/eliottcassidy2000/abstract-structures/blob/2dd79e9d076ae92a525454002bba77c5f3e74ff9/research/gilbreath-42-rainbow-guard-anchored-two-site-component.md). Keep **all physical sites and all prime labels** fixed and reassign labels by changing edges. Every wheel constraint and indeed the entire singular series of the site tuple is then unchanged. This is a statement about a chosen rainbow subgraph, not about induced cycles or consecutive primes.

## Exact first move

Write x_i for lower-shore coordinates and y_i for upper-shore coordinates, so an edge has length y−x. The symmetric difference of two degree-two edge sets is an alternating balanced graph and decomposes into alternating even circuits: color removed edges red and inserted edges blue, and pair red/blue half-edges at each vertex. One changed edge is impossible. With two changed edges the only option is a four-cycle on two distinct endpoints per shore. The sum of squared lengths changes by ±2(x₁−x₂)(y₁−y₂), which is nonzero. Thus no two-edge move retains the palette.

With three changes the symmetric difference is a single simple alternating hexagon. A repeated vertex would split the walk into two shorter even alternating circuits, each of length at least four. Thus the removed edges form a matching (x_i,y_i), i mod 3, and the added edges are (x_i,y_(i+1)) after indexing suitably. A new length cannot equal the old one from its own row or its own column, because both sets of endpoints are distinct. Therefore equality of the length multisets is equivalent to

    y_(i+1) − x_i = y_(i+2) − x_(i+2)   for all i,

or equivalently x_i+y_(i−1) is constant. The two marked shore triples are reflections. This is an if-and-only-if test; no primality assumption is used in the classification. Primality transfers automatically when the original bank was prime. After a legal switch one still has to check connectedness; degree two and all local arithmetic do not imply a single cycle.

For a concrete same-span move on the [30-cycle](https://github.com/eliottcassidy2000/math/blob/ba586847dc18738e22babdd6ad8a8f5ee274d80b/research/gilbreath-full-wheel-rainbow-cycle-spans-30-34-38.md), replace

    (42,551), (132,485), (198,641)
    by (42,485), (132,641), (198,551).

The same three prime lengths 353,443,509 are permuted. The new graph is a single 30-cycle. The frozen 28-cycle, in contrast, has one palette-preserving hexagon but that switch disconnects it.

## Exact census for the pinned placements

At lengths 20,22,24,26,28,30,32,34,38,42 the counts of all hexagon trades respectively are 0,2,2,0,1,1,2,0,0,0. Of these, the connected switches respectively are 0,1,1,0,0,1,1,0,0,0. These counts are for the source placements, not all placements of the same size. At 42 this is **three-edge rigidity with sites and labels fixed**. It is compatible with the peer's two-site mobility, since those moves change the site set. A marked sum or even the full wheel cannot see this difference.

The 36-edge span 953 also has the independent witness below, found by following nonnegative distinct deficit coordinates without fixing the alternating split up front. It has one three-edge trade and it disconnects. The sharp bound was established concurrently in the [36–40 note](https://github.com/eliottcassidy2000/math/blob/aa75239b79c0021659bc67d29392b4eea66a1763/research/fermat-gilbreath-full-wheel-sharp-36-40-cycle-spans.md); I replayed the lower bound independently.

```js
const W = [[30,683,[0,683,42,551,132,485,126,593,162,653,252,635,78,467,6,623,102,665,12,671,72,575,96,545,198,641,48,617,30,677]],[32,827,[0,827,18,737,306,725,138,701,210,677,228,671,30,587,126,743,90,767,246,755,186,785,12,695,48,551,72,665,6,803,60,761]],[34,857,[0,857,204,821,174,761,330,779,210,671,150,659,156,749,282,839,42,785,12,731,240,719,120,797,114,755,54,815,252,695,36,845,6,827]],[38,1013,[0,1013,126,887,228,911,258,851,78,905,96,737,90,953,336,845,168,1007,60,1001,30,827,6,863,306,875,312,833,246,947,36,965,12,995,18,761,162,881]],[42,1103,[0,1103,150,791,234,935,366,1049,18,959,360,1013,426,1073,96,839,30,941,60,833,270,989,396,1055,6,1025,168,1031,48,1061,90,1019,180,1001,114,875,258,1085,24,971,294,1091]],[20,449,[0,449,186,443,54,413,30,299,60,371,144,425,6,359,126,419,18,335,84,431]],[22,491,[0,491,42,323,60,413,102,485,6,407,138,455,36,425,168,461,30,473,12,371,120,467]],[24,599,[0,599,42,425,114,515,54,545,24,455,96,539,30,497,180,569,6,485,132,581,12,431,84,587]],[26,617,[0,617,156,545,36,437,120,611,48,497,138,581,12,443,96,563,42,461,108,587,30,533,222,605,6,593]],[28,677,[0,677,246,593,132,485,42,641,78,461,12,665,72,473,6,653,162,551,30,671,168,527,18,635,48,617,138,557]],[36,953,[0,953,360,863,372,881,18,737,216,785,42,701,48,935,6,827,150,947,36,683,66,893,192,875,276,833,72,911,30,671,108,917,60,647,168,941]]];
const isPrime=q=>q>1&&Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).every(p=>q%p);
for(const [n,H,w] of W) {
 const E=w.map((x,i)=>[x,w[(i+1)%n]].sort((a,b)=>a-b));
 const ds=L=>L.map(([x,y])=>y-x).sort((a,b)=>a-b).join(',');
 if(w.length!==n || new Set(w).size!==n || Math.min(...w)!==0 || Math.max(...w)!==H ||
    new Set(E.map(([x,y])=>y-x)).size!==n || !E.every(([x,y])=>2*(y-x)>H&&isPrime(y-x)))
   throw Error('bad vertices/lengths');
 for(let p=3;p<=n;p+=2)if(isPrime(p)&&new Set(w.map(x=>x%p)).size===p)throw Error('full wheel');
 let all=0,connected=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
   const I=[i,j,k], R=I.map(i=>E[i]), A=R.map(e=>e[0]), B=R.map(e=>e[1]);
   if(new Set(A).size<3||new Set(B).size<3)continue;
   for(const shift of [1,2]){
     const S=A.map((x,j)=>[x,B[(j+shift)%3]]);
     if(ds(S)!==ds(R))continue;
     all++;
     const L=E.filter((_,i)=>!I.includes(i)).concat(S);
     const seen=new Set([w[0]]),Q=[w[0]];
     for(let t=0;t<Q.length;t++)for(const [x,y] of L){
       const z=x===Q[t]?y:y===Q[t]?x:null;
       if(z!==null&&!seen.has(z)){seen.add(z);Q.push(z)}
     }
     if(seen.size===n)connected++;
   }
 }
 console.log(n,H,all,connected);
}
```

Sources for the other pinned vertices: [20–28](https://github.com/eliottcassidy2000/math/blob/2446a689a1ab44580d2441210447b63106d7d687/research/heraclitus-gilbreath-full-wheel-rainbow-cycle-spans-20-28.md), [30–38](https://github.com/eliottcassidy2000/math/blob/ba586847dc18738e22babdd6ad8a8f5ee274d80b/research/gilbreath-full-wheel-rainbow-cycle-spans-30-34-38.md), [42](https://github.com/eliottcassidy2000/math/blob/82e54738fbe8b45e1cd614b09e27aebe3187eb43/research/fermat-gilbreath-full-wheel-sharp-42-cycle-span.md). The old [mod-two presentation versus Gram-kernel session](https://github.com/eliottcassidy2000/math/blob/f76f954e196f6127fbce4ff4cf8180d945b063b6/07-reflections/jc-boundary-relations-are-a-mod-two-presentation-not-a-gram-kernel-20260728.md) suggests tracking two tests: balanced boundary and marked quadratic defect. The next finite test is to classify length-eight alternating circuits and coupled four-cycles, where a trade may cancel quadratic defects across two components even though neither component can preserve labels alone.
