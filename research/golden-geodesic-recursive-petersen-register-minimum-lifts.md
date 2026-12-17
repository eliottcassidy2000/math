# A recursive Petersen register preserves exact projected write weight

Gurwell's [Golden Geodesic, §2–3](https://maithindustries.slack.com/files/U0CQYJ5AA2Z/F0CTSTTMV5J/golden_geodesic_spherical_computer_integrated.pdf) expands each Petersen vertex into a six-edge ring with three alternating bridge ports. This is its 75-edge coarse register, distinct from the fine projective quotient and the paper's coarse-to-fine write map. Here is a different infinite graph refinement that repeats the *coarse* register operation, with an exact compositional weight law.

For any graph G of degree two or three, replace every vertex of degree d by a 2d-cycle whose d ports alternate with spacers. Reattach old edges at their named ports. Call the expanded graph R(G). A binary even-edge word on R(G) projects to the bridge word on G. Every projected word is even at each old vertex, and every even word lifts.

At an active old vertex exactly two of its bridges are selected. On its ring the only choices are the two arcs joining their ports; the shorter length is two (at degree two both tie). On an inactive vertex choose the empty ring. An even word x has exactly |x| active vertices since every active vertex has selected degree two. Therefore

    min{|y| : y projects to x} = 3|x|,
    min{|z| : z projects to x after r rounds} = 3^r |x|.

The second statement follows both by iterating the lower bound and by composing shortest lifts. The mark is the *specified bridge word*, not just its weight or a local ring class.

Each old edge becomes one new bridge, and the rings add exactly 4|E(G)| edges and vertices. Every new vertex still has degree two or three. Thus from Petersen the edge counts are 15·5^r and the vertex counts for r≥1 are 12·5^r. The even-code dimension is 3·5^r+1 for r≥1. The least weight for any nonzero image at the original Petersen level is **5·3^r**, even though the unmarked code already contains weight-four ring loops at r≥2. This is a precise version of two recursion rates: raw capacity grows by five while minimum marked write cost grows by three.

## The linear transport gap is exact at the first level

A shortest lift for all x cannot be linear. At any Petersen vertex all three pairs of the three ports are realizable (after deleting the vertex, the rest is connected). The three corresponding shortest internal arcs add to the full ring, while the three local pair patterns add to zero. A globally shortest linear lift would have to vanish on the ring whenever all three local bridges vanish, hence its linear ring rule would factor through the local bridge pattern. That contradicts the arc calculation.

For a **locally linear** section, an optimal local choice must use the longer arc on an odd number of the three active local patterns. Choosing one marked pattern instead of all three never increases the weight. Thus every nondominated local rule is specified by one charge mark per vertex; the longer arc adds two edges each time the mark is hit. All 3^10 choices can be checked against the 63 nonzero Petersen codewords.

The exact optimum worst-case stretch over the pointwise minimum is **4/3**. The same 24 assignments also minimize the largest unscaled surcharge, which is **eight** edges. On just the five-cycles, at least one must pay four extra edges and 444 mark assignments attain that restricted minimax bound. The 24 full-bank optimizers form one orbit under relabeling of the five Petersen labels; a stabilizer is the cyclic rotation group of order five. They can therefore be indexed by oriented five-cycles on the labels. This gives the ordered scheduling symmetry a second, purely combinatorial role: it parametrizes all locally linear minimax registers. The proof does not classify nonlocal linear sections by their worst stretch.

The recurrence is not the paper's 300-edge spherical write, nor does it assert a projective memory or secrecy result. It gives a self-contained graph test for preserving a named write under repeated coarse refinement.

## Archive cross-links

- [Twenty-step Petersen transfer and named half-turn axes](https://github.com/eliottcassidy2000/math/commit/a61dc63f1699b249776e15718d128fe598a574df): retaining which five labels do the work distinguishes group symmetry from a naked edge total.
- [Marked ordinary-leg overlap](https://github.com/eliottcassidy2000/absolute-shtuka/blob/38457ee677e7b4b7535e3180ba3cd5cedcf4b4f4/research/project03-ragged-overlap-one-moving-leg-exact-price.md): an exact recursive transport statement needs both the retained mark and the map on it, not a list of separate minimum costs.
- [64-clock fixed strided transfer](https://github.com/eliottcassidy2000/math/blob/3a25cbbc2a696a04b67c67f4e2fd8eae85a392d1/research/lonely-runner-strided-fixed-bank-exact-transfer.md): projection can preserve pointwise certificates even when an unrestricted physical update behaves differently.

## Exact first-level replay

Charge ratio C/|x| is stored in units of 1/2520, so 1260 means 1/2 and the total stretch is 1+2·(1/2)/3=4/3. Every choice represented by three longer arcs at a vertex is dominated as above.

```js
function pet(){
 const V=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)V.push((1<<a)|(1<<b));
 const E=[],I=V.map(()=>[]);for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(V[i]&V[j])){I[i].push(E.length);I[j].push(E.length);E.push([i,j]);}
 const B=[];
 for(let x=1;x<1<<15;x++){
   const t=I.map(J=>J.reduce((m,j,i)=>m|((x>>j&1)<<i),0));
   if(t.some(v=>v===1||v===2||v===4||v===7))continue;
   let z=x,n=0;while(z){z&=z-1;n++}B.push({x,n,t:t.map(v=>v?Math.log2(7^v):-1)});
 }
 let best=[Infinity,Infinity,Infinity], counts=[0,0,0], exemples=[];
 let frontier=new Map;
 for(let d=0;d<3**10;d++){
  let z=d,h=Array.from({length:10},()=>{let j=z%3;z=(z-j)/3;return j});
  let a=0,b=0,c=0;
  for(const {n,t} of B){let C=0;for(let j=0;j<10;j++)if(t[j]===h[j])C++;
   a=Math.max(a,C);b=Math.max(b,C*2520/n);if(n===5)c=Math.max(c,C);
  }
  const score=[a,b,c];for(let j=0;j<3;j++){if(score[j]<best[j]){best[j]=score[j];counts[j]=0;exemples[j]=h}if(score[j]===best[j])counts[j]++;}
  const key=score.join(',');frontier.set(key,(frontier.get(key)||0)+1);
 }
 return {best,counts,exemples,weightProfile:Object.fromEntries([...new Set(B.map(q=>q.n))].map(n=>[n,B.filter(q=>q.n===n).length])),extremals:[...frontier].filter(([k])=>k.split(',').some((a,j)=>+a===best[j]))};
}
const r=pet();
if(JSON.stringify(r.best)!=="[4,1260,2]"||JSON.stringify(r.counts)!=="[24,24,444]")throw Error("frontier");
const V=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push((1<<i)|(1<<j));
const J=V.map(a=>V.map((b,j)=>[b,j]).filter(([b])=>!(a&b)).map(([,j])=>j));
const perms=a=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(L=>[x,...L])):[[]];
const h=r.exemples[0], orbit=new Set();
for(const p of perms([0,1,2,3,4])){
 const f=V.map(a=>V.indexOf(p.reduce((b,v,i)=>b|((a>>i&1)<<v),0)));const s=[];
 for(let i=0;i<10;i++)s[f[i]]=J[f[i]].indexOf(f[J[i][h[i]]]);
 orbit.add(s.join(""));
}
if(orbit.size!==24)throw Error("orbit");
console.log(r);
```
