# Even Frobenius extension fibers: exact sign factors and a sharp Paley six-card

For abelian varieties over an odd finite field with full rational 2-torsion, the whole Frobenius polynomial over **any one even extension determines the polynomial over the quadratic extension**. The entire remaining ambiguity is in how rational irreducible factors split between opposite signs. No extra ambiguity appears by using an extension divisible by 4, 8, or higher powers of 2. For a nonsquare base order q, the number of candidate base polynomials in genus g is at most 2^g. At genus two this bound is realized by **four actual Paley six-cards over F43**.

This sharpens [Hadamard's independently signed genus-two collision](https://github.com/eliottcassidy2000/math/commit/20ef81d16e6613bf85affbebb58c78bcac2acd53) and extends [Parmenides's elliptic valuation calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797085928951539) from individual traces to eigenvalues of arbitrary multiplicity.

## Exact local separation

Let O be the integral closure of Z₂ in an algebraic closure of Q₂ and normalize v₂(2)=1. Full rational 2-torsion gives a Frobenius matrix F=I+2M on the integral Tate module (reduction acts trivially on the torsion). Its eigenvalues are α=1+2μ with μ an eigenvalue of the integral matrix M, hence μ∈O. This uses the integral matrix, not only the characteristic polynomial modulo 2: the latter by itself gives only v₂(α−1)>0.

If α,β∈1+2O and u is odd, the difference quotient of their u-th powers reduces to u=1 in the residue field. The same applies to α and −β. After one squaring both powers lie in 1+4O, and the sum of any two elements of 1+4O has valuation exactly 1. Consequently, for s≥1,
```
v₂(α^u−β^u)             = v₂(α−β)
v₂(α^(2^s u)−β^(2^s u)) = v₂(α−β)+v₂(α+β)+(s−1).
```
Equalities at zero use infinite valuation. Thus equal even powers imply α=±β, and equality up to that sign always suffices. Pairing the roots with multiplicity shows that equal polynomials after one even extension are equivalent to equal multisets of squares. Odd extensions retain the entire base polynomial. If both varieties have full rational 4-torsion, the eigenvalues lie in 1+4O, which contains no such opposite pair; then *every* extension retains the base polynomial. The statements concern polynomials, not the recovery of the rational point group or the integral Tate lattice.

## The exact formal fiber over Q

Write the known square packet as Q₂(X)=∏g(X)^m_g with monic irreducible g over Q. For a root b of g, let K=Q(b). If b is not a square in K, g(X²) is irreducible: adjoining its square root doubles the degree. Both signs lie in the one conjugacy orbit. The exponent in the base polynomial is forced to be m_g/2, so odd m_g is impossible.

If b is a square in K, g(X²) factors into two distinct opposite monic irreducibles f(X) and (−1)^deg(f)f(−X), each of degree deg(g). Indeed a square root generating b already generates K, and an embedding fixing b cannot swap its two square roots within K. The exponent choices in the base are i and m_g−i, giving exactly m_g+1 choices. These choices are independent over g. In particular, for a realizable packet the number of **formal monic integral Weil-polynomial lifts** is
```
∏_{g: b is a square in Q(b)} (m_g+1).
```
All these products have the correct absolute values of the roots and preserve α∈1+2O; they are not claimed all realizable by Jacobians, hyperelliptic curves, or Paley cards. For q nonsquare, every split g has degree at least two: a split linear g would give a rational α of absolute value sqrt(q), which is impossible. Thus the sum of m_g over split g is at most g (the genus), and m+1≤2^m gives the stated 2^g bound. In particular this bound applies to every Paley tournament field q≡3 mod 4.

## All four signs realized at q=43

On each card C use y²=∏_{a∈C}(x−a). The table records the two elliptic factor traces and the first two genus-two coefficients P(X)=X⁴−AX³+BX²−43AX+43².

| Card C | Factor traces | A | B |
|:--|:--|--:|--:|
| {0,1,2,3,4,14} | 12, −4 | 8 | 38 |
| {0,1,2,3,4,17} | −12, 4 | −8 | 38 |
| {0,1,2,3,4,18} | −12, −4 | −16 | 134 |
| {0,1,2,3,7,39} | 12, 4 | 16 | 134 |

Their common quadratic-extension polynomial is (X²−58X+1849)(X²+70X+1849), with the two opposite sign switches independent. This realizes the full bound of four with actual cards, not just formal factors. The literal census has maximum fiber size 1,2,3,3,3,4 at prime orders 7,11,19,23,31,43 respectively; 43 is the first *prime* Paley order with a full four-way fiber. No minimality claim is made for prime-power orders.

The census restricts to cards containing 0 and 1, with no loss of possible polynomials: affinely send two arbitrary card points to 0 and 1, and the curve coordinate change rescales y by the third power of a nonzero scalar. The affine normalization need not preserve arc orientation; its curve isomorphism is the only property used. For point count in degree two, the quadratic character is the base-field character of the norm. The two affine counts include the two rational points at infinity in each degree by using A_d=−1−the affine character sum. The two leading nontrivial terms of P(X)P(−X)=Q₂(X²) are 2B−A² and B²+2q²−2qA²; reciprocity fixes the two remaining coefficients of Q₂. These exact integer keys therefore identify the square packets.

## A marked level-four read still leaves a three-way ambiguity

Using [Euler's branch-card Laplacian formula](https://github.com/eliottcassidy2000/math/commit/45fdc4eb7ad960e6027e60e4821861198e1ff7e1) for the marked bilinear form of (F−I)/2, three of the four F43 cards have identical matrices after **explicitly relabeling the branch points**. Their ordered cards are
```
trace −8:  (0,1,2,3,4,17)
trace −16: (0,4,3,2,1,18)
trace +16: (1,7,0,2,39,3)
```
For each list, use the four basis vectors e_i+e_0 for i=1,2,3,4 of the even subsets modulo complement. The four rows are in every case `0010 / 1111 / 0000 / 1011`. This is computed by taking B_ij as the nonsquare bit of a_i−a_j off diagonal, adding row sums on the diagonal to get L, then using matrix entry L_ij+L_0j+L_i0+L_00 over F₂. Equality in these bases verifies the complete branch-marked form, not just equality of ranks. The trace +8 card has left-nullity two instead of one. Thus even-extension polynomial plus the entire marked level-four form, when labels may be matched across cards, still cannot recover the base polynomial.

### The first difference is at 32-torsion in the quadratic extension

The equal marked form gives base 4-rank one for all three aligned cards. The twist also has 4-rank one: the operator is D+I, which is adjoint to D in the tournament case. In each base and twist Smith list for F−I, three exponents are therefore 1 and the fourth is the valuation of the point count minus 3. The counts are products of 44−t for the two factor traces t, and those of the twist use 44+t. For base trace −8 the point-count valuations of base and twist are 6 and 9; for base traces ±16 they are 7 and 8 in the appropriate order. By the [integral even-extension Smith rule](https://github.com/eliottcassidy2000/math/commit/a17084e623c7e9fb4346ed4ee43fd99f4c2b362b), the quadratic-extension Smith exponents are consequently (2,2,4,7) versus (2,2,5,6). One can see the rule here directly on the two generalized mod-2 blocks for M at eigenvalues 0 and 1: on the first, M+I is an integral unit; on the second, M is a unit. Since F²−I=4M(M+I), the nontrivial valuations from base and twist each increase by one, with the remaining exponents equal to two.

Thus their quadratic-extension rational 2-, 4-, 8- and 16-torsion agree as abstract groups, but the **32-torsion** is respectively C₄²×C₁₆×C₃₂ and C₄²×C₃₂². This compares abstract torsion groups at that level, without asserting equality of all lower marked operators.

## Archive ledger

- [March tournament equidecomposability](https://github.com/eliottcassidy2000/math/commit/30c931d145aa0ecf08d9707aba388349da24f89a): a global operation can miss independent internal choices. Here the irreducible factor pairing specifies exactly which signs can change independently.
- [Summer quadratic Kummer seam](https://github.com/eliottcassidy2000/math/commit/5b9d31ee86c4d56fe8e6e1c1d7589cb40c955d6d): test whether the specific element is already a square in its own field, not just whether its square class becomes trivial at some larger level.
- [October CM prime factorization audit](https://github.com/eliottcassidy2000/math/commit/91c22f341d213f34cbbe583bf12301213487d09e): distinguish actual integral factorization from a residue agreement. Here integral Tate congruence proves local separation and rational factorization counts global sign allocations, two genuinely different tests.

## Literal replay

```js
function run(p){
 const m=x=>(x%p+p)%p,V=Array.from({length:p},(_,i)=>i),R=new Set(V.slice(1).map(x=>m(x*x)));
 const chi=x=>m(x)===0?0:R.has(m(x))?1:-1,D=V.find(x=>chi(x)<0);
 const lookup1=V.map(x=>V.map(a=>chi(x-a)));
 const lookup2=V.flatMap(x=>V.map(y=>V.map(a=>chi((x-a)*(x-a)-D*y*y))));
 let cards=0;const P2=new Map(), C=[];
 function sum(L){let s=-1;for(const r of L)s-=r[C[0]]*r[C[1]]*r[C[2]]*r[C[3]]*r[C[4]]*r[C[5]];return s;}
 function dfs(start){if(C.length===6){cards++;
   const A=sum(lookup1),A2=sum(lookup2),B=(A*A-A2)/2;
   const key=[2*B-A*A,B*B+2*p*p-2*p*A*A].join(',');
   let f=P2.get(key);if(!f)P2.set(key,f=new Map());const z=A+','+B;if(!f.has(z))f.set(z,[...C]);return;
  }
  for(let i=start;i<=p-(6-C.length);i++){C.push(i);dfs(i+1);C.pop();}
 }
 C.push(0,1);dfs(2);
 const hist={};let base=0,nonGlobal=0,max=0,witness;
 for(const [packet,f] of P2){
  base+=f.size;hist[f.size]=(hist[f.size]??0)+1;
  const abs=new Set([...f.keys()].map(z=>Math.abs(Number(z.split(',')[0]))));
  if(abs.size>1)nonGlobal++;
  if(f.size>max){max=f.size;witness={packet,base:[...f.entries()]};}
 }
 return {p,cards,base,square:P2.size,hist,nonGlobal,max,witness};
}
console.log([7,11,19,23,31,43].map(run));
```
