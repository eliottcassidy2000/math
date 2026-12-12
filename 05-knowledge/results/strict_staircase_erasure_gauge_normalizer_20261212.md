# Exact frame symmetries of staircase diagonal erasure

**Proved.** For the [staircase product and its partial erasure fibers](https://github.com/eliottcassidy2000/math/blob/a68954e4bf988d711ff8e1dee681f1bb68eafa86/05-knowledge/results/strict_staircase_optimal_diagonal_probe_placement_20261212.md), suppose the erased interior diagonal positions are S⊂{2,…,m−1}. Keep the remaining output entries indexed. We ask which changes of middle frame descend to a well-defined permutation of these fibers, not just which preserve a scalar rank.

Write R_i={i,i+1}×{i−1,i} for the rectangle of a diagonal erasure at i. If (r,c) independently permutes seam rows and seam columns, then it preserves the partition into erasure fibers **if and only if** (r,c) permutes {R_i:i∈S}.

### Proof of the test

Any invisible difference lies in the integral span of the balanced rectangles R_i, by the mixed difference formula in the preceding note. Each R_i is itself witnessed by two permutation matrices that exchange just two assignments: complete either matching on those two rows and columns using the same bijection of their complements. An invisible difference changing exactly two assignments must be one such rectangle: in shifted tridiagonal coordinates two distinct rows have two common possible columns only when adjacent, and the shared pair of columns then forces the rectangle. A rectangle centered at i∉S changes an observed diagonal value, so is not invisible. A coordinate relabeling preserves support sizes and the property of changing just two assignments. This proves necessity; permuting the signed rectangle basis up to signs proves sufficiency.

Independent row and column frames: a run of ℓ≥2 consecutive erased indices gives a paired path of ℓ rectangles. It can move to any equally long run, using either the same direction on both shores or simultaneous reversal. No other internal moves preserve a path of ℓ≥2 edges. For an isolated erased index each shore may independently swap its two ends. Inactive row and column coordinates can be permuted freely and independently. These describe all moves because consecutive rectangles are exactly those sharing a row-vertex and a column-vertex.

### One shared Frobenius frame

For r=c=σ the test has more force. The intersection of the row and column index pairs of R_i is {i}; therefore the image rectangle has center j=σ(i)∈S. Its two sides pin σ(i−1)=j−1 and σ(i+1)=j+1. Thus **σ must translate each ordered triple (i−1,i,i+1)**. Overlapping triples have equal translation offsets. Components of the union of these marked triples, connected by overlaps, can consequently only move to components with the same normalized pattern of centers. In each matching component the translation is unique, and all unused ports are unconstrained. This is an explicit recognition and counting rule: multiply a factorial for each equal-pattern component bank and one factorial for the unused ports.

In particular, if every interior diagonal position is erased and m≥3, there is only one overlap component, using every port. **No nonidentity simultaneous middle relabeling descends to the erased-fiber quotient.** Independent frames still have two possibilities when m≥4, because the two shores can reverse about different centers. The case m=3 also has the two independent end-swaps before requiring a common frame.

This is an obstruction at the level of complete measurement fibers. A Frobenius permutation is not a valid endomorphism of that quotient merely because it preserves the number of coordinates or the number of possible readings. The result is integral; it applies without change to residues when the modulus is ≥m, so no two output counts are identified by wraparound. At smaller moduli one must specify a new fiber problem. No assertion on a global absolute base follows.

### Exact replay

Checks the common-frame group count in 2,754,351 permutation-mask cases through width eight. Separately checks the actual matrix readings, without the rectangle criterion as input, in 1,070 frame-mask cases through width five.

```js
function* permutations(a,k=0){if(k===a.length){yield a.slice();return}for(let i=k;i<a.length;i++){[a[i],a[k]]=[a[k],a[i]];yield* permutations(a,k+1);[a[i],a[k]]=[a[k],a[i]];}}
let checks=0;
for(let m=1;m<=8;m++){
 const I=Array.from({length:m},(_,i)=>i), ps=[...permutations(I.slice())]; 
 for(let mask=0;mask<(1<<Math.max(0,m-2));mask++){
  const S=I.filter(i=>i>0&&i<m-1&&(mask&(1<<(i-1)))); const T=new Set(S);
  const used=new Set();const g=[];
  for(const i of S){for(const j of [i-1,i,i+1])used.add(j);if(!g.length||i-g[g.length-1].at(-1)>2)g.push([]);g.at(-1).push(i);}
  const shapes=new Map();for(const a of g){const key=a.map(x=>x-a[0]).join(",");shapes.set(key,(shapes.get(key)||0)+1);}
  const fact=n=>n<2?1:n*fact(n-1);const expected=fact(m-used.size)*[...shapes.values()].reduce((q,x)=>q*fact(x),1);
  let actual=0; for(const p of ps){if(S.every(i=>T.has(p[i])&&p[i-1]===p[i]-1&&p[i+1]===p[i]+1))actual++;checks++;}
  if(actual!==expected)throw Error([m,mask,actual,expected]);
 }
}
console.log(checks);
let direct=0;
for(let m=2;m<=5;m++){
 const I=Array.from({length:m},(_,i)=>i), ps=[...permutations(I.slice())];
 for(let mask=0;mask<(1<<(m-2));mask++){
  const S=I.filter(i=>i>0&&i<m-1&&(mask&(1<<(i-1)))), T=new Set(S);
  const view=f=>I.flatMap(i=>I.filter(j=>i!==j||!T.has(i)).map(j=>f.slice(i+1).filter(b=>b<j).length)).join(",");
  const classes=ps.map(view), vs=new Map(ps.map((p,i)=>[p.join(","),classes[i]]));
  for(const p of ps){
   const image=v=>{const out=[];for(let i=0;i<m;i++)out[p[i]]=p[v[i]];return vs.get(out.join(","));};
   const seen=new Map();let stable=true; for(let j=0;j<ps.length;j++){const x=classes[j], y=image(ps[j]);if(seen.has(x)&&seen.get(x)!==y){stable=false;break;}seen.set(x,y);}
   const expected=S.every(i=>T.has(p[i])&&p[i-1]===p[i]-1&&p[i+1]===p[i]+1);
   if(stable!==expected)throw Error([m,mask,p]);direct++;
  }
 }
}
console.log(direct);
```
