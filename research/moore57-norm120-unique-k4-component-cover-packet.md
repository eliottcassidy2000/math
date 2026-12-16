# Norm 120: one tetrahedron per shore after the twelve- and sixteen-vertex cover test

Conditional on the Moore-57 graph and a squared-norm-120 integral −8 word, each cubic deficiency shore has at most **one** K₄ component. Thus **259≤n₀≤280** for ambient vertices missing the support. The earlier [bound of three](https://github.com/eliottcassidy2000/math/blob/d79a00d5630012ba93216a37daaa4bfb67f955c8/research/moore57-norm120-four-five-tetrahedra-excluded.md) uses the two-sheet cover obstruction. The new step handles every possible large target component.

## A large component can service at most one tetrahedron

Recall [the covering from the rectangular incidence block](https://github.com/eliottcassidy2000/math/blob/7ace03ef496518fbc07499090ba8aba294cd76ce/research/moore57-norm120-eight-vertex-cover-excludes-seven-k4.md): a non-K₄ target component touched by a source K₄ is a covering of K₄. Its order must be divisible by four. Two distinct source tetrahedra touching it would give two *orthogonal* covers: the ordered pair of colors at each target vertex must be different, since two equal ordered pairs would give two common support neighbors to a source pair. Hence orders >16 are immediately impossible for two covers. Order eight was handled in the linked proof. The remaining orders 12 and 16 also cannot have two orthogonal covers, as certified below.

Root the target covering at the star of one base vertex. Label the fibers by transporting the sheet labels along this star, so the three lifted star edge permutations are all the identity. The remaining three base edges are arbitrary permutations on the k sheets. This lists every possible connected k-lift, without having to enumerate cubic graphs. For each lift compute the square graph. A covering of K₄ is precisely a proper four-coloring of this square: each closed star then has all four colors, which is the local covering condition. Normalize each coloring by its four colors on the same closed star, and enumerate the remaining choices by minimum domain size. Relabeling colors does not affect orthogonality. Among **194** connected star-normalized three-lifts and **12,858** connected star-normalized four-lifts, none has a pair of orthogonal colorings. These are presentation counts, not isomorphism counts.

```js
function perms(a){return a.length===0?[[]]:a.flatMap((x,i)=>perms(a.slice(0,i).concat(a.slice(i+1))).map(q=>[x,...q]));}
function runCover(k){
 const P=perms(Array.from({length:k},(_,i)=>i));
 let best=0, ex=null,hist={},count=0;
 for(let a of P)for(let b of P)for(let c of P){
  const N=4*k, A=Array.from({length:N},()=>[]);
  let j=0;for(let x=0;x<4;x++)for(let y=x+1;y<4;y++){
   const p=x===0?P[0]:[a,b,c][j++];for(let t=0;t<k;t++){const u=k*x+t,v=k*y+p[t];A[u].push(v);A[v].push(u);}
  }
  const vis=new Set([0]);for(const u of vis)for(const v of A[u])vis.add(v);if(vis.size<N)continue;count++;
  const S=A.map((s,x)=>[...new Set([...s,...s.flatMap(y=>A[y])])].filter(y=>x!==y));
  let options=Array(N).fill(15), col=Array(N).fill(-1),colours=[];
  function set(i,c){const touch=[];col[i]=c;for(const v of S[i])if(options[v]&(1<<c)){touch.push(v);options[v]^=1<<c;}return touch}
  function pop(x){return (x&1)+((x>>1)&1)+((x>>2)&1)+((x>>3)&1)}
  function go(){
   let v=-1,d=5;for(let i=0;i<N;i++)if(col[i]<0&&pop(options[i])<d){v=i;d=pop(options[i]);}
   if(v===-1){colours.push(col.slice());return;}
   const w=options[v];for(let c=0;c<4;c++)if(w&(1<<c)){const t=set(v,c);go();col[v]=-1;for(const j of t)options[j]^=1<<c;}
  }
  [0,...A[0]].forEach((x,j)=>set(x,j));go();
  const compat=colours.map((x,i)=>colours.map((y,j)=>j>i&&new Set(x.map((v,k)=>4*v+y[k])).size===N));
  let local=0;
  function clique(L,last){if(L.length>local){local=L.length;if(local>best){best=local;ex={a,b,c,list:L.map(i=>colours[i])}}}
   for(let j=last;j<colours.length;j++)if(L.every(i=>compat[i][j]))clique([...L,j],j+1);
  }
  clique([],0);hist[local]=(hist[local]??0)+1;
 }
 return {k,best,hist,count,ex};
}
const L=[runCover(3),runCover(4)];
if(JSON.stringify(L.map(x=>[x.count,x.best,x.hist]))!==
 JSON.stringify([[194,1,{"1":194}],[12858,1,{"1":12858}]]))throw Error("lift packet");
```

## Return to the quotient Gram

For two distinct source tetrahedra, the component quotient inner product is 1. No non-K₄ target can now contribute, because it cannot touch both. A target K₄ contributes 1/4 when both touch it and zero otherwise. Therefore two source tetrahedra force **four distinct target tetrahedra**, contrary to the preceding all-shore bound of three. Reversing shores gives the claim on each side.

Consequently at most one size-four clique can be selected by an outside vertex. The outside ledger gives n₃≤18 when n₄=1, and n₃≤20 when n₄=0, so n₃+3n₄≤21. Since n₀=280−n₃−3n₄, the claimed range follows. This does not exclude norm 120 or prove anything unconditional about its ambient graph.

**Archive transfers.** The [March tournament coefficient hierarchy](https://github.com/eliottcassidy2000/math/commit/ab7e67a885bc5f3d401aac3452418c2935a16511) distinguishes compact marginals from the first joint interaction; here individually correct square colorings need a simultaneous pair-of-colors test. The [pure quartic local arrow clocks](https://github.com/eliottcassidy2000/math/commit/cb5db478fb6cf790b75f951fde3f0ffa8a9594bc) keep a genuine map on a named object distinct from the projections in smaller charts; the normalized three permutation coordinates similarly keep maps attached to one common cover. The [tetrahedral prime-ending braid chambers](https://github.com/eliottcassidy2000/math/blob/92d624919e7cc19415c07463eef89804c64b764e/05-knowledge/results/prime_ending_braid_wheel_magic_ghost_20261209.md) eliminate the marked star using current conservation; here gauge normalization removes the star permutations but not the surviving three-edge compatibility.
