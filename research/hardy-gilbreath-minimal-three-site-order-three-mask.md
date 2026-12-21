# Six colors are necessary and sufficient for 3-torsion at three sites

This sharpens [Fermat's unread-triple addition compiler](https://github.com/eliottcassidy2000/math/blob/d4ad18ef46147254b9254fa19e2d4034f1596cad/research/fermat-gilbreath-three-site-unread-torsion.md) at order three. At three sites the minimal palette for a 3-primary defect is **six colors**, even allowing repeated colors on an unread inventory. Six distinct squarefree unread triples suffice:
```
012, 035, 045, 125, 134, 234.
```
The torsion is precisely ℤ/3, without any edits. This refers to the unread complement of the inventory marginal map, not to two disconnected zero shores or a mask realized by successive primes.

## A short integral witness

The shared right side of every relation is t. Compare 012 with 125, 035 with 045, and 134 with 234. These unit eliminations give x₀=x₅=a, x₁=x₂=b, x₃=x₄=c. The remaining three readings are a+2b=2a+c=b+2c=t. Set u=b−a, v=c−a. Then v=2u and u=2v, so 3u=0. Eliminate t and v integrally. Only one free gauge and the torsion ℤ/3 remain in the width-one slope coordinates. Additional unused higher slopes contribute only free summands.

This is a three-cycle of pair blocks, not an ordinary odd-cycle obstruction: each read measures both members of one block and one member of the next block. Doubling therefore winds nontrivially around a triangle. With only squarefree reads on five colors, complementation changes triples to pairs and replaces t by the sum of all colors minus t. The shared-right-side graph law then shows there is no torsion at all, since two disjoint odd cycles already require six colors.

## Minimality even with repeated colors

It suffices to exclude m=5 by embedding smaller palettes in it. Any unread inventory with all three sites of one color has a private level-three slope, so remove that row and column via a unit pivot. The remaining rows have three slope entries equal to one and a −1 in the shared constant column. Remove the first color's first slope using the universal primitive gauge (all remaining slopes shift together, and t shifts by three times that amount). Ten columns remain.

It is unnecessary to enumerate all unread masks. Fix a covector z modulo 3. Form the maximal mask consisting of every remaining row annihilated by z. If some smaller mask has rank loss mod 3, it has a modular kernel vector not coming from a reduction of its integral kernel. This follows from Smith form, since the integral kernel is primitive. That vector's maximal mask must also have rank loss: an integral lift annihilating the larger mask would annihilate the smaller one. Thus 3^10=59,049 maximal masks suffice. None has rank loss. The rational comparison in the replay is exact using the prime 65521: every nonzero minor has absolute value at most 2^10 by Hadamard's inequality, so it cannot vanish there. This proves minimality for 3-primary torsion; the repeated-color check is not an all-odd-prime classification.

```js
function comp(k,d){
 if(d===1)return [[k]];
 const A=[];for(let i=0;i<=k;i++)for(const a of comp(k-i,d-1))A.push([i,...a]);return A;
}
function inv(x,p){let y=1;for(let j=p-2;j;j>>=1,x=x*x%p)if(j&1)y=y*x%p;return y;}
function rank(A,p){
 const B=A.map(a=>a.map(v=>(v+p)%p));let r=0;
 for(let j=0;j<(B[0]?.length||0);j++){
  const i=B.findIndex((a,i)=>i>=r&&a[j]!==0);if(i<0)continue;
  [B[i],B[r]]=[B[r],B[i]];
  const u=inv(B[r][j],p);
  for(let i=r+1;i<B.length;i++)if(B[i][j]){
   const z=B[i][j]*u%p;for(let k=j;k<B[i].length;k++)B[i][k]=(B[i][k]+p-z*B[r][k]%p)%p;
  }
  r++;
 }
 return r;
}
const M=comp(3,5).filter(a=>Math.max(...a)<3)
 .map(a=>a.flatMap(u=>[1,2].map(k=>+(k<=u))).slice(1).concat(-1));
for(let c=0;c<3**10;c++){
 let q=c,z=[];for(let j=0;j<10;j++){z.push(q%3);q=Math.floor(q/3);}
 const A=M.filter(a=>a.reduce((s,v,i)=>s+v*z[i],0)%3===0);
 if(rank(A,3)!==rank(A,65521))throw Error("five-color counterexample "+c);
}
const E=["012","035","045","125","134","234"];
const A=E.map(e=>Array.from({length:5},(_,j)=>+e.includes(String(j+1))).concat(-1));
if(rank(A,65521)!==6||rank(A,3)!==5)throw Error("six-color witness");
```

## Stronger result: all five-color torsion is at most one copy of ℤ/2

There is an analytic replacement for the finite lower bound, covering every prime and every mask at once. First remove the monochromatic triples by private pivots. Write xᵢ for the level-one slope and yᵢ for the level-two slope. For a fixed doubled color i, every unread inventory 2eᵢ+eⱼ gives xᵢ+yᵢ+xⱼ=t. If this family is nonempty, choose one such row as a pivot for yᵢ. All other rows in the family now become unit relations xⱼ=xⱼ′. The row never touches any other level-two slope. Apply this for every i, then contract the resulting equality graph by unit eliminations. Unused slopes are free.

Label the five original colors by their equality classes. For each remaining squarefree triple, replace its row by its complementary pair: its right side changes from t to (the sum of all five original level-one variables)−t, an invertible integral change of the shared constant. After contraction a pair is an ordinary edge or a loop. The shared-constant graph argument from Fermat's note holds also with loops (a loop immediately supplies 2x=t′). The torsion is exactly (ℤ/2)^{max(b−1,0)}, where b counts nonbipartite components of this quotient graph. A loop needs two distinct original colors in its class before contraction, and a nonbipartite component without loops needs at least three original colors. Hence b≤2. This proves that no odd-primary torsion can occur on ≤5 colors, even with repeated inventories, and the only possible nontrivial torsion there is ℤ/2.

Here is an attaining width-three mask using five colors. Take squarefree triples 012 and 034. Also unread are the three inventories with doubled 3 and single 0, 1, or 2, and the two with doubled 0 and single 3 or 4. The above eliminations identify x₀=x₁=x₂=a and x₃=x₄=b; the two squarefree rows impose t=3a=a+2b. So the quotient has exactly ℤ/2 torsion. On four colors, squarefree triples instead complement to a single color after the same contraction. Those remaining relations can all be eliminated by unit pivots, so no torsion occurs. Embedding in four colors handles smaller palettes. Thus **five colors are the first possible torsion at width three, and six are the first possible odd torsion**, with or without the repeated rows allowed for the lower bound.
