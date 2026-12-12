# A single Smith form counts survival at every depth in a marked projector diagram

**Dec 12, 2026.** For a finite marked wild-return diagram with one known integral compatible projector tuple, **the entire same-seed fiber is linear in Cayley coordinates**, even when its transport maps are noninvertible. If the resulting integral linear map has kernel rank f and nonzero Smith exponents a₁,…,aᵣ, the exact number of distinct depth-n projector tuples that extend through depth n+j is
```
2^[ f(n−1) + ∑_i min(n−1, max(a_i−j,0)) ],  n≥1, j≥0.
```
Thus the Smith list gives the whole survival profile, not only the final cutoff. The model is a finite dyadic transport diagram, not an absolute shtuka. The statement extends the [single-root Cayley fiber](https://github.com/eliottcassidy2000/math/commit/ca373a0e87479304d51321abaa5b5e6a94450af5) and [single-chart stopping test](https://github.com/eliottcassidy2000/math/commit/1ca6db74d7cde869872701fb22dbce3d86ac2779).

## Exact finite Cayley coordinate

At vertex i take an integral unimodular alternating lattice, a primitive balance vector e_i (or zero), and a self-adjoint idempotent E_i killing e_i. Assume the reference tuple commutes with each local return and intertwines each integral transport D_ji: D_ji E_i=E_j D_ji. At depth n, reduce modulo 2^n and consider any other such tuple F_i with F_i≡E_i mod 2.

At one vertex put A=F−E, B=F+E−I. The Cayley coordinate is Z=A B⁻¹; B is a unit since B≡I mod 2. Then Z is even, skew-adjoint, kills e, and
```
EZ+ZE=Z.
```
This is valid in the finite ring: no division by 2 is needed. Indeed A,B are self-adjoint and anticommute, so Z is skew-adjoint; B e=−e and A e=0. Also EA+AE=A−A² and [E,B]=−AB. Substituting [E,B⁻¹]=B⁻¹A gives EZ+ZE−Z=−A²B⁻¹−AB⁻¹A=0.

Conversely from such Z recover
```
F=(I−Z)⁻¹ E (I−Z).
```
The result is idempotent, reduces to E and kills e. It is self-adjoint because (I−Z)(I−Z)*=I−Z² commutes with E, using EZ+ZE=Z. Rearrangement gives Z(F+E−I)=F−E, proving the inverse formula at every depth.

If a linear map intertwines both original projectors, it intertwines the two differences A and the two denominators B, then also B⁻¹, hence the Z coordinates. Conversely a map intertwining both E and Z intertwines F by the displayed inverse. This uses invertibility of the denominators, **not** of the transport map. The same applies to local commutation by treating a return as a map from a vertex to itself. All reductions commute with the Cayley formulas.

## Smith count for lift depth

The off-diagonal condition EZ+ZE=Z leaves just a map from ker E to im E and the negative adjoint map back. Imposing Ze=0 means that map vanishes on the primitive marked vector in ker E. Thus the local conditions themselves form a free integral lattice M_i whose reduction gives exactly the finite local coordinate space. Write Z_i=2 z_i, with z_i∈M_i modulo 2^(n−1).

Stack the linear transport and commutation equations on the product of these lattices to get one integral map L. A compatible Cayley coordinate is precisely in the kernel of L modulo 2^(n−1), because the original relations were imposed modulo 2^n on 2z. In a Smith frame a nonzero factor 2^a forces its coordinate at depth n+j to be divisible by 2^max(0,n+j−1−a); reducing to depth n leaves exactly 2^min(n−1,max(a−j,0)) distinct possibilities. Each free coordinate has 2^(n−1) possibilities. This proves the formula, and taking j≥max a_i gives exactly the integral-image count 2^[f(n−1)]. For n≥2 and max a_i>0, one j less still admits false candidates on a largest-exponent coordinate, so the cutoff is sharp for this diagram.

## A noninvertible edge changes the profile

Use two identical orthogonal symplectic splits into two planes, with a primitive balance vector in the zero plane. Each local Cayley lattice has two independent coordinates. Choose returns whose two scalar block values differ by 2^a at one vertex and 2^b at the other, and choose the edge 2^c I. In either coordinate the stacked equations are 2^a x=2^b y=2^c(x−y)=0. Their Smith exponents are the two smallest of a,b,c, by the entry and two-by-two minor ideals. In particular for (a,b,c)=(3,3,1), at depth n=5 the counts surviving j=0,1,2,3 extra digits are **256,16,4,1**, as there are two copies of the coordinate calculation. Treating the edge as an invertible identification would miss the surviving phantom tuples.

## Exact replay

Enumerate both child coordinates at the deeper modulus and directly count their distinct depth-n reductions for 1,280 parameter cases:
```js
let checks=0;
for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)for(let n=1;n<=5;n++)for(let j=0;j<=3;j++){
 const base=2**(n-1),top=base*2**j,S=new Set();
 for(let x=0;x<top;x++)if(2**a*x%top===0)for(let y=0;y<top;y++)
  if(2**b*y%top===0&&2**c*(x-y)%top===0)S.add(x%base+base*(y%base));
 const [u,v]=[a,b,c].sort((x,y)=>x-y);
 const expected=2**(Math.min(n-1,Math.max(0,u-j))+Math.min(n-1,Math.max(0,v-j)));
 if(S.size!==expected)throw Error([a,b,c,n,j,S.size,expected]);
 checks++;
}
console.log({checks});
```
