# Tensor octagons always use exactly four factors

[Euler’s four-factor census](https://app.slack.com/archives/C0CR5PHT4LR/p1797074394510719) found 11,664 chordless octagons in three orbits. There are **no additional octagons using more factors**. Thus in a ternary tensor board with s factors the total is

    11,664 · binom(s,4) · 3^(s−4)     for s≥4,

and zero for s<4. In particular, the top of the depth-123 comparison board has **174,960**, split into orbits of sizes **29,160, 116,640, 29,160**. The three types have respectively **two, one, one** minimum eight-triangle fills in the full tensor block, not merely in their four-factor charts. This is a statement about linear schedule flags, not about the outcomes of comparisons.

## Why four factors suffice

A flag is a nonzero pure tensor over F₂ with two-dimensional factors. A chord between two flags exists exactly at Hamming distance one. Therefore within any chordless set there is no zero-sum subset of size ≤5: size one or two is impossible, size three is a coordinate triangle, and the quartet and quintet cases are the [previously classified](https://github.com/eliottcassidy2000/math/commit/242243849bff30bb4745565ba404815d1b0aacae) short relations. A zero-sum chordless set of eight distinct flags is automatically a circuit, since any zero-sum proper subset and its complement would both need at least six points.

Slice an octagon on any varying factor. If only two symbols occur, the two slice sums are both zero, so each slice needs at least six terms, impossible. With three symbols their tail sums must coincide. A singleton would force another singleton to duplicate its tail, a pair to sum to a pure tail, or a triple to sum to a pure tail. The first gives a cross-slice chord, the second an in-slice chord, and the third a four-term pure relation whose three remaining arms necessarily include a chord. These exclude all partitions with a singleton. We are left with **(3,3,2)** or **(4,2,2)**. Also, no tail can occur in two slices, since the two full words would give a chord.

**Case (3,3,2).** Combine the double slice with either triple to get a zero sum of five distinct pure tails. Any such quintet varies in at most three factors: it splits into a triangle and a quartet along a common pure diagonal; the triangle varies in one factor and the quartet in at most two. Thus the two tails in the double slice differ in at most three factors. If in three, both triples must use exactly those factors and cannot add an outside variation.

If the two tails differ in two factors, their sum is a nonpure matrix tensor with all other factors fixed, and a chordless triple representing it cannot vary outside those two. To see the latter, slice the triple at a supposed outside varying factor where the target has a fixed pure factor. With two occupied symbols, either the target symbol occurs and the other group would sum to zero (impossible with one or two distinct terms), or both groups must sum to the same nonpure remainder of the target (impossible for the singleton). With three occupied symbols all are singletons; the two not aligned with the target must have equal tails, giving a chord. Thus the triple cannot vary in such a factor. This bounds the original octagon by four varying factors.

**Case (4,2,2).** The two double slices give distinct decompositions of the same nonpure tail into two pure terms. As in the [pair-decomposition argument](https://github.com/eliottcassidy2000/math/commit/181cc7beee08fa9448f768d4d16fe467338d9b7a), a pair differing in three or more factors has a unique decomposition: flatten at one differing factor and the two-dimensional tail span has exactly the two original pure points. Therefore the double slices pin down two factors, and the common tail is an invertible two-factor matrix tensored with fixed vectors elsewhere.

If the four-term slice varies at an additional factor, examine it there. With two occupied symbols and the target symbol present, the other group must sum to zero, impossible with at most three chordless terms. If the target symbol is absent, both groups must sum to the same nonpure remainder, so both have size two. They are two decompositions of the same fixed-factor matrix, hence cannot vary at any *further* external factor. With three occupied symbols the sizes are 2,1,1. If the target symbol is on the double group, the two singleton tails coincide, giving a chord. Otherwise the double sum equals a pure singleton tail, giving a chord. Thus the four-term slice can free at most one additional factor, and again the original octagon varies in at most four. The 27-point census excludes three or fewer.

## Counts and fills

In a fixed four-factor chart, root the circuit at 0000 by the transitive independent relabeling action. Join its other seven words as an ordered 3+4 split with the matching XOR, retaining only minimum pair-distance two. The replay finds 1,152 rooted subsets, hence 1,152·81/8=11,664 total. Orbit sizes are 1,944, 7,776, 1,944, in the order of the representatives printed by the replay. The support bounds above make these finite counts exhaustive at every rank.

Any fill must use at least eight triangles, because no triangle can include two boundary flags. At exactly eight triangles choose one coordinate line incident to each boundary flag; even auxiliary degree is the complete test. Enumerating those choices gives two, one and one fills. An outside frozen coordinate cannot appear in a minimum fill: its two auxiliary flags change that coordinate only, so they can only be repeated by another boundary triangle changing the same coordinate from the same underlying boundary word. No other boundary word is that word. Hence the core counts are also the full-block counts. [Shannon’s outside-matching theorem](https://github.com/eliottcassidy2000/math/commit/89a694bc9cb9b9ca66851aabbe67179b12a1726a) now eliminates all further minimum fillings in the full comparison board at tensor horizons: the exterior auxiliary pairs form a matching, so their endpoints cannot cancel. Thus 2,1,1 are also the full-board minimum-fill multiplicities at depth 123.

## Replay (JavaScript)

```js

function grid(s){
 const W=[];
 function go(w,v){if(w.length===s){W.push([w,v]);return;}
 for(let t=1;t<=3;t++)go([...w,t-1],((t&1?v:0)^((t&2?v:0)<<(1<<w.length)))>>>0);}
 go([],1);return W;
}

function oct(s){
 const W=grid(s),n=W.length,C=W.map(([x])=>W.map(([y])=>x.reduce((a,z,i)=>a+Number(z!==y[i]),0)>1));
 const root=W[0][1],bag=new Map(),V=W.map((_,i)=>i).filter(i=>C[0][i]);
 for(const i of V)for(const j of V)if(j>i&&C[i][j])for(const k of V)if(k>j&&C[i][k]&&C[j][k]){
 const a=(W[i][1]^W[j][1]^W[k][1])>>>0;if(!bag.has(a))bag.set(a,[]);bag.get(a).push([i,j,k]);}
 const hit=[];
 for(const i of V)for(const j of V)if(j>i&&C[i][j])for(const k of V)if(k>j&&C[i][k]&&C[j][k])for(const l of V)if(l>k&&C[i][l]&&C[j][l]&&C[k][l]){
  const a=(root^W[i][1]^W[j][1]^W[k][1]^W[l][1])>>>0;
  const y=[i,j,k,l];for(const x of bag.get(a)??[])if(x.at(-1)<i&&x.every(z=>y.every(t=>C[z][t])))hit.push([0,...x,...y]);
 }
 return {W,hit};
}
const perms=x=>x.length?x.flatMap(y=>perms(x.filter(z=>z!==y)).map(z=>[y,...z])):[[]];
function orbit(s,W,H){
 const A=perms(Array.from({length:s},(_,i)=>i)), idx=new Map(W.map(([x],i)=>[x.join(""),i]));
 const seen=new Set,R=[];
 for(const h of H){
  if(seen.has(h.join(",")))continue;
  const set=new Set;
  for(const a of A)for(const q of h){
   const base=W[q][0],d=base.map((x,i)=>[0,1,2].filter(y=>y!==x));
   for(let b=0;b<1<<s;b++){
    const g=h.map(i=>idx.get(a.map((j,k)=>W[i][0][j]===base[j]?0:1+(d[j].indexOf(W[i][0][j])^(b>>k&1))).join(""))).sort((a,b)=>a-b);
    set.add(g.join(","));
   }
  }
  for(const p of set)seen.add(p);
  R.push({root:set.size,n:set.size*W.length/8,w:h.map(i=>W[i][0].join(""))});
 }
 if(seen.size!==H.length)throw Error("orbit closure");
 return R;
}
const w=oct(4),O=orbit(4,w.W,w.hit);
console.log({root:w.hit.length,total:w.hit.length*81/8,orbits:O});

function fills(words,extra){
 const s=words[0].length+extra,W=grid(s),idx=new Map(W.map(([w],i)=>[w.join(""),i]));
 const pts=words.map(w=>w+"0".repeat(extra));
 const edges=pts.map(w=>[...w].map((v,k)=>[0,1,2].filter(x=>x!==+v).map(x=>1n<<BigInt(idx.get(w.slice(0,k)+x+w.slice(k+1)))).reduce((a,b)=>a^b)));
 let count=0,external=0;
 function go(i,z,out){if(i===pts.length){if(!z){count++;if(out)external++;}return;}
 for(let j=0;j<s;j++)go(i+1,z^edges[i][j],out||j>=words[0].length);}
 go(0,0n,false);return [count,external];
}

const z=O.map(x=>[x.n,fills(x.w,0),fills(x.w,1)]);
if(oct(3).hit.length!==0||w.hit.length!==1152||JSON.stringify(z)!=="[[1944,[2,0],[2,0]],[7776,[1,0],[1,0]],[1944,[1,0],[1,0]]]")throw Error("octagon census");
console.log(z);
```
