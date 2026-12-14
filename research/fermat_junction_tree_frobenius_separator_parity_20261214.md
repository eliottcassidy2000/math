# A central separator parity obstructs integral Frobenius-equivariant splitting

[Hadamard's junction-tree leaf minima](https://github.com/eliottcassidy2000/math/commit/80de71122a8f542c3714a8b8198a71cb166b91b3) split nonnegative integral covers into facet-local terms. [Kaczynski's converse](https://github.com/eliottcassidy2000/math/commit/fe67181134f6d94b97d63bd6eb4fc926496890e9) is about existence of such a split before a return is marked. Here a junction tree always exists; the obstruction is asking the split to commute with the marked returns. This is a finite étale permutation model, not a construction of an absolute shtuka.

## Exact criterion

Let T be an invariant junction tree on facets F of a finite variable set. Junction means the nodes containing each variable form a subtree. Each variable has a nonempty finite phase set. A finite group G acts by variable permutations and bijections of phase sets, preserves T, and fixes a nonnegative integer function f on the phase product. Suppose f is a sum of facet functions over the integers, without requiring the sum to be positive term by term.

If G fixes the center vertex of T, then f has a G-equivariant splitting into nonnegative integer facet functions. If the center is an edge F_L—F_R, peel leaves in simultaneous rounds until only those two nodes remain, passing conditional minima toward the center. On the separator S=F_L∩F_R write
```
c(s) = min over the two private phase blocks of the remaining central function.
```
Then an integral equivariant split exists **iff c(s) is even at every separator phase whose stabilizer in G exchanges the two central facets**. If it exists it can be chosen nonnegative. Rational nonnegative equivariant splitting always exists, and twice f always splits integrally. Allowing a separate nonnegative integer term on S repairs the obstruction with precisely one unit at each bad separator phase, zero elsewhere; any such repair must spend an odd unit count there.

## Why the separator is well-defined

In a leaf F with neighbor H, its private variables F∖H occur in no remaining facet. Subtract from the residual function its minimum over those variables, keeping all other phases fixed. The difference depends only on F and is nonnegative, with minimum zero in every fiber over F∩H. The new residual is the conditional minimum itself, so it is also nonnegative and remains facet-local via the old decomposition. Each disjoint round commutes with G. At a fixed center vertex this finishes the split.

For the central edge, write its residual as R(s,x,y) with left private phase x and right private phase y:
```
R(s,x,y) = A(s,x) + B(s,y) + c(s),
min_x A(s,x) = min_y B(s,y) = 0 .
```
These two zero-minimum functions and c are determined by R; an edge swap exchanges A and B. Every central split differs from A,B by a division u(s)+v(s)=c(s) of the separator value. Nonnegative terms require u,v≥0. If the stabilizer of s swaps the facets, u=v, so parity is necessary. Otherwise choose any integral division at a representative phase and transport it along its orbit; the stabilizer fixes both named sides, so this is consistent. At a swap-fixed phase use equal halves. For necessity in the original tree, normalize **any** candidate equivariant split by subtracting its leaf minima and transferring them to the neighboring facet. The removed terms are exactly the canonical zero-minimum terms above, even for a signed candidate. Thus alternative choices away from the center cannot absorb the obstruction. Rational equal halves and the minimal separator repair follow from the same formula.

## Two actual Frobenius returns pass separately and fail jointly

Use the biquadratic field K=Q(√5,√13). On the two central facets use the sign of √5: its negative swaps the private binary variables a,b. On the common binary phase s use the product of the two signs: a negative product flips s. These are finite continuous Galois actions, equivalently finite étale phase sets. Let f(a,b,s)=a+b+1. Its central budget is c(s)=1 at both phases.

At the unramified prime 3, the quadratic Frobenius signs at (5,13) are (−,+), since 5≡2 and 13≡1 mod 3. This return swaps the facets and flips the phase, so it fixes no separator phase and admits an integral split: allocate the separator unit by s to opposite sides. At 11 the signs are (+,−): 5 is a square and 13≡2 a nonsquare. This return flips the separator without swapping facets, so assigning the constant unit to one side works. Their product swaps facets and **fixes** the separator. One integral split invariant under both would also be invariant under that product, which would have to halve 1. It cannot. The two returns commute as permutations and each individually passes; joint positive integral descent has strictly more information. Inverting 2 or retaining the shared separator term repairs it.

Here classical Frobenius acts on a finite Galois shadow and on local coefficient tables only. The genuine absolute-shtuka and analytic comparisons do not follow.

## Finite replay

In every invariant two-facet binary example below, the candidate central splittings are enumerated directly and compared to the stabilizer criterion. The search checks 10,620 invariant inputs across five groups and gets 310 obstructions.

```js
const pats=[[0,0],[0,1],[1,0],[0,2],[2,0]];
const groups=[[0],[0,1],[0,2],[0,3],[0,1,2,3]];
const images=(g,a,b,s)=>[...(g&1?[b,a]:[a,b]),s^(g>>1)];
let tested=0,obstructed=0;
for(const a0 of pats)for(const a1 of pats)for(const b0 of pats)for(const b1 of pats)
for(let c0=0;c0<=3;c0++)for(let c1=0;c1<=3;c1++){
 const A=[a0,a1],B=[b0,b1],c=[c0,c1];
 const f=(a,b,s)=>A[s][a]+B[s][b]+c[s];
 for(const G of groups){
  let inv=true;
  for(const g of G)for(let s=0;s<2;s++)for(let a=0;a<2;a++)for(let b=0;b<2;b++)if(f(a,b,s)!==f(...images(g,a,b,s)))inv=false;
  if(!inv)continue;
  const predicted=!G.includes(1)||c.every(z=>z%2===0);
  let got=false;
  for(let i=0;i<=c0;i++)for(let j=0;j<=c1;j++){
   const v=[i,j];const h=(side,s,x)=>side?B[s][x]+c[s]-v[s]:A[s][x]+v[s];
   let ok=true;
   for(const g of G)for(let q=0;q<2;q++)for(let s=0;s<2;s++)for(let x=0;x<2;x++)if(h(q,s,x)!==h(q^(g&1),s^(g>>1),x))ok=false;
   got ||=ok;
  }
  if(got!==predicted)throw Error([A,B,c,G]);
  tested++;if(!got)obstructed++;
 }
}
console.log({tested,obstructed});
```
