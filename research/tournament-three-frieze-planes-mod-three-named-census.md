# Three signed frieze planes over F3: thirteen-vertex capacity and named census

Extend [the tournament simplex/frieze/MC3 dictionary](https://github.com/eliottcassidy2000/math/blob/2e4a20ca25917d5df166fd63d535426e6dbb3e64/research/tournament-simplex-frieze-mc3-paired-smith-returns.md) from two planes to three. The known finite-geometry capacity 13 of W(5,3) is recorded in [the discussion of this case and its sources](https://arxiv.org/abs/2611.00943). The anchored replay below independently proves the capacity and gives an exact count and its tournament interpretation: 117,573,120 projective point sets attain it; they give 159,667,200 **labeled tournament switching classes**. No unlabeled classification or positive frieze tiling is asserted.

## Normalize a named triangle before reading the whole simplex

Take the standard alternating pairing on F3^6. A nonorthogonal projective pair can always be sent to e1,e2: choose representatives with pairing one and extend the pair to a symplectic basis. The third point has representative e1±e2+w, with w in the perpendicular four-space. A global anti-symplectic change fixing the first two projective points swaps the two signs. Alternating changes on the four-space are transitive on its nonzero vectors, so the only two triple types are w=0 and w=e3.

If w=0 there is a shortcut: any further point must normalize to e1−e2+u. Pairing between such further points is exactly the four-space pairing on their u's. A family with more than one further point has no u=0 and cannot repeat a four-space line. The two-plane bound is seven; the whole collinear-pinned family therefore has at most ten points. The maximum pinned at the independent triple is exactly 13. The following replay checks that there are 14,256 ways to extend that named ordered triple by ten further points, and zero ways to add eleven. Greedy coloring only supplies an upper bound on the number of remaining clique vertices; branches are not pruned in a 13-set count until its target falls strictly above that bound.

## From pinned to global counts

There are 364 choices for the first projective point. A second point not orthogonal to it has 243 choices: fix the pairing to one to obtain a uniquely normalized representative in an affine hyperplane. Once this pair is fixed, there are 160 choices for an independent third (two signs times 80 nonzero perpendicular vectors). Every 13-set contains only independent triples, since a collinear triple would cap it at ten. Double-count ordered anchor triples to obtain
```
364 · 243 · 160 · 14256 / (13·12·11) = 117573120.
```
Every such set spans the whole alternating space: in a proper subspace the form has rank at most four, and quotient by its radical injects the nonorthogonal points, giving capacity seven. Label the points 1 through 13. Choosing representatives changes the tournament only by vertex switching. Conversely, two labeled lists induce the same switching class only if their matrices agree after choosing representative signs; their equal Gram relations on spanning lists then extend to a unique symplectic matrix on the full space. Projective stabilizers of a labeled list are trivial: the individual signs of its isometric lift must all be equal, because every paired inner product is nonzero. Therefore the number of labeled switching classes is the set count times 13!, divided by |PSp(6,3)|=4,585,351,680. Each class contains 2^12 actual labeled tournaments. A named class is never its own converse under switching alone, since the product of the three requested sign changes on every triangle would be −1. Permuting labels is a different question.

[Kaczynski’s independent classification](https://github.com/eliottcassidy2000/math/blob/c1ecd76d23a8da230ae2fce004f31e093c81b0ac/research/tournament-simplex-three-ternary-planes-cyclic-13-stabilizer.md) caught a factor-of-ten arithmetic error in the initial posted totals and proves that the classes form a single orbit under relabelling. The pinned counts and capacities were unchanged.

## Deterministic replay in F3

```js
const V=[];
for(let x=1;x<729;x++){
 const v=Array.from({length:6},(_,j)=>Math.floor(x/3**j)%3);
 if(v.find(Boolean)===1)V.push(v);
}
const f=(a,b)=>(a[0]*b[1]-a[1]*b[0]+a[2]*b[3]-a[3]*b[2]+a[4]*b[5]-a[5]*b[4])%3;
function count(t,k){
 const B=[[1,0,0,0,0,0],[0,1,0,0,0,0],[1,1,t,0,0,0]];
 const W=V.filter(v=>B.every(u=>f(u,v)));
 const P=W.map((v,i)=>({v,i,d:W.filter(w=>f(v,w)).length}))
          .sort((a,b)=>b.d-a.d||a.i-b.i).map(x=>x.v);
 const bit=P.map((_,i)=>1n<<BigInt(i)), ids=new Map(bit.map((x,i)=>[x,i]));
 const E=P.map(u=>P.reduce((m,v,i)=>f(u,v)?m|bit[i]:m,0n));
 let n=0;
 function walk(R,h){
  if(h===k){n++;return;}
  const seq=[],col=[];let rem=R,c=0;
  while(rem){c++;let pool=rem;
   while(pool){
    const b=pool&-pool,i=ids.get(b);
    seq.push(i);col.push(c);rem^=b;pool&=~(b|E[i]);
   }
  }
  for(let j=seq.length-1;j>=0;j--){
   if(h+col[j]<k)return;
   const i=seq[j];walk(R&E[i],h+1);R^=bit[i];
  }
 }
 walk((1n<<BigInt(P.length))-1n,0);
 return n;
}
if(count(0,7)!==368640||count(0,8)!==0||count(1,10)!==14256||count(1,11)!==0)
 throw Error("anchored census");
const total=364n*243n*160n*14256n/(13n*12n*11n);
if(total!==117573120n || total*6227020800n/4585351680n!==159667200n) throw Error("global arithmetic");
```
The choice of triple, rather than just the number of pairings or an unmarked determinant sign, is what reduces the independent case to 108 candidates. This is the same structural distinction as named returns versus one synchronous return, but not a tiling constraint or a reduction about complexity classes.
