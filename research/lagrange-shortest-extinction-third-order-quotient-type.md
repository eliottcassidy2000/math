# A third-order recursive-defect coefficient distinguishes quotient types

Use [Shannon's exact tree-defect polynomial recursion](https://github.com/eliottcassidy2000/math/blob/ffec3ae44ad7834b23554db2062ca0d5b50ff3d6/research/shannon-shortest-extinction-tree-defect-polynomial.md), with fixed torsion quotient Q of order q>=4, torsion size h tending to infinity, and E_2(h;z)=Z_(C2)(h;z). Write B_4(z)=(3z^4+z^3)/4.

**Proved:** there is a single quotient invariant alpha(Q) such that
```
 Z_Q(h;z) = E_2(h;z)^(q/2) + alpha(Q) B_4(z)/h^3 + O_Q(h^-4).
```
It is the expected sum of R(H)/2 over all order-four nodes H in a uniformly chosen anchored recursive coset tree of Q. It obeys the sharp bounds q/4 <= alpha(Q) <= 3q/4. Equality at the lower end holds exactly for cyclic Q, at the upper end exactly for elementary abelian Q. Exact values distinguish all abelian groups of each fixed order through 16.

## 1. Recurrence and probability interpretation

For order four the stated polynomial identity is exactly Shannon's formula with alpha(Q)=R(Q)/2: it is 1 for C4 and 3 for C2 squared. At q>=8, the second (non-torsion hyperplane) summand of Shannon's exact recursion starts at order h^(1-q), so cannot contribute at order three. Squaring the previous-level expansion changes its correction to 2 alpha(K)B_4/h^3+O(h^-4), because E_2=1+O(1/h) in coefficient norm. All index-two subgroups K have equal order, so the uncorrected E_2 power is common to every summand. Hence

    alpha(Q)=2 sum_[Q:K]=2 w_K alpha(K),
    w_K=R(K)^2 / sum_[Q:J]=2 R(J)^2.

In a uniform recursive listing the probability of picking first hyperplane K is exactly w_K by [Littlewood's tree-count formula](https://github.com/eliottcassidy2000/math/blob/8c00d1558a909fb8e0d317a1a8f7e1dccf1d6c0e/research/littlewood-shortest-extinction-coset-tree-classification.md). Conditional on it, both translated branches independently have the uniform anchored law on K. Thus the recurrence is the expectation of the stated sum, not a uniform subgroup-chain average.

There are exactly q/4 size-four nodes in any such balanced tree. Each has R(H)/2 equal to 1 or 3, giving the bounds. A finite abelian 2-group is cyclic iff every order-four subgroup is cyclic, and is elementary abelian iff every order-four subgroup is elementary abelian (for the non-elementary case, a cyclic order-four subgroup is obtained from an element of order >=4). Every specified order-four subgroup is contained in an index-two chain up to Q and that chain occurs with strictly positive probability down one branch, since every allowed hyperplane weight is positive. Therefore a noncyclic non-elementary group has positive probability of each size-four type somewhere in its tree, so both inequalities are strict.

## 2. Exact rational table

Use the known R counts, not the all-shortest count, to weight the hyperplanes. For C4×C2 the index-two subgroup multiset is C2² once and C4 twice; their weights are 36 and 4,4. Thus alpha=2(3·36+1·8)/44=58/11.

| quotient Q | alpha(Q) |
|---|---:|
| C4 | 1 |
| C2² | 3 |
| C8 | 2 |
| C4×C2 | 58/11 |
| C2³ | 6 |
| C16 | 4 |
| C8×C2 | 428/41 |
| C4² | 116/11 |
| C4×C2² | 18428/1565 |
| C2⁴ | 12 |

For C8×C2 the index-two subgroup multiset is C8 twice, C4×C2 once. The weights are 16² twice and 176² once. For C4² it is three copies of C4×C2. For C4×C2² it is one C2³ and six C4×C2, weighted by 1008² and 176². Substitution gives the table. The order-sixteen middle entries are genuinely distinct, despite the small gap between 428/41 and 116/11. No injectivity claim is made for higher sizes.

Another concrete observable: if X is the number of elementary order-four nodes, then alpha=q/4+2 E[X]. The third-order coefficient therefore reads a mean of an internal recursive group structure without recovering its complete tree.

## Three archive mechanisms

- [Session 311 exact recursive symmetry atlas](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/session311_recursive_symmetry_20261113/README.md) distinguishes a fixed polynomial from an entire family of group orders; here a universal low-order defect polynomial acquires an actual group-dependent third-order invariant.
- [S271 positive orbit-weight mixture](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/session271_predictive_tournaments_20261111/ensemble/PROOF.md) warns that averaging unlabeled classes uniformly loses automorphism weights. Here the correct hyperplane probability is proportional to a squared recursive count, not uniform over subgroup types.
- [THM-3115 monomial-fiber Newton transport](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/01-canon/theorems/THM-3115-low-degree-monomial-fibre-newton-refinement-transport.md) motivates isolating the first nonuniversal coefficient and transporting it across refinement channels; here all common terms factor first, leaving a positive expectation over four-node defects.

This concerns the abstract signed-extinction coset tree. It does not identify physical prime-gap lifts or the leading Gilbreath wall.

## 3. Exact extension to all groups through order 512

The index-two characters of an abelian type with exponent partition p=(a_1,...,a_t) are binary nonzero vectors. If the least exponent among coordinates on which a character is nontrivial is b, its kernel lowers one exponent b by one. Indeed choose an active coordinate of exponent b; elementary changes of generators in every active coordinate of larger or equal exponent eliminate their signs by adding that chosen generator, so only its parity remains. If m_b is the multiplicity of b and g_b is the number of larger exponents, the number of such characters is (2^m_b−1)2^g_b. Thus the recurrence can be evaluated directly on integer partitions, with rational alpha and integer R, no listing search.

Exact comparison for all partitions of 2,...,9 (groups of orders 4 through 512) gives no duplicate alpha values: respective type counts are 2,3,5,7,11,15,22,30. This is a finite separation test, not injectivity at arbitrary order. Nor is alpha merely monotone under dominance of exponent partitions: at order 32 the type (3,1,1) strictly dominates (2,2,1), yet alpha is larger, 57890216/2459311 versus 174274088/7406239. In particular group-order and subgroup rank alone do not determine this coefficient.

```js
function gcd(a,b){return b?gcd(b,a%b):a}
function red(n,d){let g=gcd(n,d);return [n/g,d/g]}
function add(a,b){return red(a[0]*b[1]+b[0]*a[1],a[1]*b[1])}
function mul(a,b){return red(a[0]*b[0],a[1]*b[1])}
function* parts(n,max=n){if(!n){yield [];return}for(let b=Math.min(n,max);b>=1;b--)for(let a of parts(n-b,b))yield [b,...a]}
let memo=new Map([["1",{R:1n,A:null}]]);
function rec(p){let key=p.join(",");if(memo.has(key))return memo.get(key);
 let e=p.reduce((a,b)=>a+b,0),sum=0n,A=[0n,1n];
 for(let b of new Set(p)){
  let m=p.filter(x=>x===b).length,g=p.filter(x=>x>b).length;
  let w=(2n**BigInt(m)-1n)*2n**BigInt(g);
  let z=p.slice();z[z.indexOf(b)]--;z=z.filter(Boolean).sort((a,b)=>b-a);
  let sub=rec(z),wt=w*sub.R**2n;sum+=wt;
  if(sub.A)A=add(A,mul([wt,1n],sub.A));
 }
 let R=2n**BigInt(e-1)*sum;
 A=e===2?red(R,2n):mul([2n,sum],A);
 let out={R,A};memo.set(key,out);return out;
}
for(let e=2;e<=9;e++){
 let vals=[...parts(e)].map(p=>rec(p).A.join('/'));
 if(new Set(vals).size!==vals.length)throw Error('collision '+e);
 console.log(e,vals.length);
}
```
