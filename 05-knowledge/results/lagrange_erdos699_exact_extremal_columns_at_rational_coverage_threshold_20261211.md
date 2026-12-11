# The exact integer columns at the rational-strip coverage threshold

**Proved.** For a binomial row n≥5 and 1≤j≤n/2, define the rational
address budget

    B(n,j)=min { 2q+|hn−qj| : gcd(h,q)=1, 0≤h/q≤1/2, q>0 }.

The universal bound B(n,j)≤2√n is sharp. Exactly the following columns
attain it:
n=m² is an even square (m even) and at least one sign satisfies

    j ± 2 ≡ 0 (mod 2m),    gcd(m/2,(j ± 2)/(2m))=1.

There are phi(m/2) such columns in that row. At the budget 2√n, these
are also **exactly** the columns with three reduced addresses. No
integer row n≥5 has four addresses at this exact budget, though general
unimodular lattices do attain four at the normalized threshold.
These are address counts only; they do not prove a prime witness
in [Erdős #699](https://conjectures.io/problems/erdos699-erdos-699).
They complement [Shannon's critical overlap law](https://github.com/eliottcassidy2000/math/commit/59aff357cce12bc01b641a7e769994a69fc49278).

## 1. Equality in the square packing and the integer lattice

Write u=hn−qj. In the integer lattice of all (q,u), send (q,u)
to (2q+u,2q−u). Its determinant is 4n and the L-infinity norm
of the transformed vector is exactly 2|q|+|u|. Let s=2√n.
If the shortest nonzero norm were greater than s, translate open
axis-parallel squares of a slightly larger side by the lattice.
They would pack disjointly but have area greater than the covolume.
Thus the shortest norm is at most s. At n≥5 neither a shortest nor
any threshold vector can have q=0 (the smallest such norm is n).
Choose the sign with q>0. The numerator can be brought into
[0,q/2] without increasing its discrepancy, by reflection at
q/2 or choosing zero outside the full unit interval. A shortest
vector has coprime q,h, since otherwise division shortens it.
This proves the stated universal bound.

If the shortest norm is s, the lattice translates of closed
s-squares tile the plane: interiors are disjoint and their area
matches the covolume. Such a lattice has a primitive vector along
one coordinate axis of length s. For a short proof, inspect the
right edge of the origin square. Its neighbors on the right that
share a positive-length part of the edge all have horizontal
offset s. If one covers the whole edge its vertical offset is
zero. Otherwise two successive neighboring vertical intervals
meet, and their centers differ by (0,s). In either case a side
vector is present, and is primitive because no shorter vector
exists. Conversely if a side vector of length s is primitive,
complete it to a lattice basis. The other vector has transverse
coordinate of magnitude s by the determinant, so any nonzero
vector has norm at least s.

A side vector means q=s/4=m/2 and u=±m, so m=√n must be an
even integer. Its numerator is (j±2)/(2m) and primitivity is
exactly the displayed gcd test. For r=m/2≥3, the two signs
each give phi(r)/2 possibilities: coprime numerators h between
1 and r/2, reflected about r/2 to count the pairs. The endpoint
r/2 is not coprime when r is even and r≥4. For r=2 there is
one accepted column j=6. The two signs cannot share a column
since 2m does not divide 4. Also j=n/2 is not extremal for n≥5,
so all its shortest-vector representatives at an extremal column
already have admissible numerator after choosing q>0.

## 2. Exactly three addresses at equality, never four

Two distinct primitive directions in the transformed square
at budget s can have determinant only 4n or 8n in absolute
value. The latter requires two distinct corners of the square
on different diagonal lines, since it is the maximal possible
determinant. One of those lines corresponds to q=0, where
no threshold point exists for n≥5. Thus every pair of
threshold directions is a basis. Sorting by ratio u/q with
q>0 shows that in any three directions their middle vector is
the sum of the other two: its coefficients in the outer basis
are both one by the pair determinants. Four directions are
impossible since both inner ones would have to be that sum.

If there are three, let the outer vectors be a,b. Scale by s
so the entries of a,b,a+b are in [-1,1]. Both rows of the
matrix [a b] lie in the hexagon
|x|≤1, |y|≤1, |x+y|≤1 and their determinant has absolute
value one. Two vertices of this hexagon have determinant
in {−1,0,1}; each vertex has exactly two partners of
determinant +1, and no two distinct vertices have the same
two such partners. Writing each row as a convex combination
of vertices, equality in the determinant bound forces at
least one row to be a vertex, and the other on its
unit-determinant edge. If that vertex is (1,0) the other
row has second entry ±1, so b is a side vector.
Permuting the three vectors a,b,−a−b and reversing signs
gives the same conclusion at every hexagon vertex.
The side vector is primitive, so this is an extremal column.

Conversely, at an extremal column take a side vector and
complete it to a basis. Up to reversing axes the basis is
(s,0),(t,s) with 0≤t<s. One cannot have t=0, since this
would supply both coordinate side vectors, forcing
2m to divide 4. For 0<t<s the three primitive directions
in the square are the side and the two translates of the
second basis vector having first coordinate between −s and
s. All are admissible, proving the exact multiplicity.

## 3. A near-extremal nonsquare family

For integers a≥2 put b=a+1, n=2(a²+b²), j=2(a+b).
The original (q,u) lattice has basis (a,2b),(b,−2a),
as the two congruences hold and the determinant is n.
The shortest cost is 2(a+b)=2√(n−1): for coefficients
c,d the norm is 2(|ac+bd|+|bc−ad|). If both are nonzero
and of the same sign the first term is at least a+b;
with opposite signs the second term is. A single nonzero
coefficient gives the same minimum. Thus the extremal bound
is approached with O(n^(-1/2)) absolute gap even on
infinitely many nonsquare rows.

## Replay

The exact integer replay checks 489,996 binomial columns,
101 equality columns with exactly three addresses, and the
300 near-extremal nonsquare rows. It does not perform a prime
factorization or count actual common-prime witnesses.

```js
const g=(a,b)=>b?g(b,a%b):Math.abs(a);
function budget(n,j){
 let best=2+j,ties=1;
 for(let q=1;2*q<=best;q++){
  const u=q*j,h=Math.floor(u/n);
  for(const w of [h,h+1])if(w>=0&&2*w<=q&&g(q,w)===1){
   if(q===1&&w===0)continue;
   const z=2*q+Math.abs(n*w-u);
   if(z<best){best=z;ties=1}else if(z===best)ties++;
  }
 }
 return [best,ties];
}
const phi=r=>Array.from({length:r},(_,k)=>k+1).filter(x=>g(x,r)===1).length;
let points=0,edge=0;
for(let n=5;n<=1400;n++){
 const m=Math.floor(Math.sqrt(n)),even=m*m===n&&m%2===0,r=m/2;
 let attained=0;
 for(let j=1;j<=n/2;j++){
  const [z,ties]=budget(n,j);
  let total=0;for(let q=1;q<=m;q++){
   const t=q*j,h=Math.floor(t/n);
   for(const w of [h,h+1])if(w>=0&&2*w<=q&&g(q,w)===1&&(2*q+Math.abs(n*w-t))**2<=4*n)total++;
  }
  if(z*z>4*n)throw Error("coverage");
  const wanted=even&&[-2,2].some(d=>(j+d)%(2*m)===0&&g(r,(j+d)/(2*m))===1);
  if((z*z===4*n)!==wanted)throw Error([n,j,z,wanted]);
  if((total===3)!==wanted||total>3)throw Error(['threshold',n,j,total]);
  if(wanted){if(ties!==3)throw Error(['tie',n,j,ties]);edge++;attained++;}
  points++;
 }
 if(attained!==(even?phi(r):0))throw Error("count");
}
for(let a=2;a<=301;a++){
 const n=4*a*a+4*a+2,j=4*a+2;
 if(budget(n,j)[0]!==4*a+2)throw Error("near edge");
}
console.log({points,edge,near:300});
```
