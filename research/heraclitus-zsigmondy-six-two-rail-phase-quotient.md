# Zsigmondy's six: equal periods, a two-state shared read, and three relative phases

In [the prime-wheel comparison](https://github.com/eliottcassidy2000/math/blob/afb4b1a7b444dddc729e81d663b09b88efc0a27f/research/heraclitus-six-hole-wheel-side-bit-and-s6-two-rail-quotients.md), the same 2→6 hole-count transition can give different apices because it forgets the extension side. Here is an exact arithmetic model of what an even stronger shared read can forget. It does **not** identify the wheel with an arithmetic orbit or an automorphism tower.

## At six, a new prime, new depth, and a new return are three different questions

In [Bang–Zsigmondy's terminology](https://www.maths.ed.ac.uk/~chris/papers/n_squared6.pdf#page=6), a primitive prime at stage n is a prime dividing 2^n−1 but not any earlier term. At n=6, 63=3²·7. The primes 3 and 7 were already present at stages 2 and 3. The new cyclotomic factor Φ₆(2)=3 adds a valuation at the old prime 3, not a new prime name. Nevertheless both the prime-power board 9 and the squarefree board 21 have exact return period six for repeated multiplication by 2 starting from 1. On 21, the two local periods are 2 and 3 and combine to six; on 9, six is already the period of one prime-power board.

Let O_m be the actual orbit of 1 modulo m under multiplication by 2, with the marked starting point. Reduce O_9 and O_21 modulo their common divisor 3. The shared read has two states; it knows parity of step but not the three-phase register. The pairs of local states with the same shared read number 18; **only six** are obtained at the same step. The generalized Chinese remainder theorem identifies the 18 pairs with 18 residues mod 63. Under simultaneous multiplication by 2 these split into three distinct cycles of length six, with representatives 1, 46, 37. Only the cycle of 1 is the genuine combined orbit. In particular a compatible residue pair need not be a simultaneously reachable one.

The invariant is the difference of the two marked step indices modulo 6: compatibility says it is even, while genuine synchrony says it is zero. This is an exact three-class quotient; the group of compatible pairs modulo the diagonal orbit is C₃. No problem about finding a step for an unmarked input is used.

## The shared-read failure recurs beyond the primitive-prime exception

Let k≥1, h=3^(k−1), and q any prime divisor of 2^(2h)+2^h+1. This positive odd integer is 1 mod 3, so q≠3. Put a=2^h. Modulo q, a is a nontrivial cube root of unity: a=1 would force q=3. The order of 2 modulo q therefore equals 3^k, since it divides 3^k but does not divide h. On the left board L=3^(k+1), the order of 2 is m=2·3^k by v₃(2^(2u)−1)=1+v₃(u). On the right board R=3q it is the same m by coprimality of 2 and 3^k. Both reduce to the two-state O_3. Therefore
    |O_L ×_(O_3) O_R| = m²/2,
    |O_lcm(L,R)| = m,
    (O_L ×_(O_3) O_R) / O_lcm(L,R) ≅ C_(3^k).
The last map sends a *known pair of marked step indices* (i,j), with i≡j mod 2, to (j−i)/2 mod 3^k. Generalized CRT embeds the synchronized orbit diagonally in the fiber product. Each coset is one m-step component of the compatible set.

Meanwhile Φ_(2·3^k)(2)=a²−a+1 has 3-adic valuation exactly one, from (a³+1)/(a+1) and the elementary lifting-the-exponent identity for 3. At k=1 this polynomial is 3, producing the Zsigmondy exception. At k≥2 it is larger than 3 and has a prime divisor ℓ≠3. Then a³=−1 mod ℓ with a≠−1 (else ℓ=3), so a has order 6 and 2 has order 2·3^k modulo ℓ. Thus a primitive **prime** reappears, while the two-state agreement still fails to recover synchrony. At k=2, (L,R)=(27,219), both periods are 18, only 18 of 162 compatible pairs synchronize, and the primitive prime is 19. The recurring seam defect and the exceptional primitive-prime defect are distinct.

## The group-tower comparison

The cyclic orbit group C₆ really has iterated automorphism-group types C₆ → C₂ → 1, because Aut(C₆) consists of exponent multipliers ±1. Its canonical inner map is trivial, not the nontrivial parity projection from period six to period two. For C_(2·3^k), the automorphism group is cyclic of order 2·3^(k−1), since the units modulo 3^k are cyclic; so the cyclic tower removes one factor of 3 per step. The shared arithmetic read removes the entire factor 3^k at once. Their output sizes agree in the first k=1 case only. For S₆, by contrast, the tower grows to Aut(S₆) of order 1,440 and stabilizes; C₂ is its *outer quotient*, not the next group. Thus the common usable pattern is “the small read preserves type but not the marked address,” not a claim that the three arrows coincide.

## Exact small replay (JavaScript)

```js
const req=(x)=>{if(!x)throw Error('check failed')};
function orbit(m){let a=[],x=1;do{a.push(x);x=2*x%m;}while(x!==1);return a;}
for (const [k,q] of [[1,7],[2,73],[3,262657]]) {
  const L=3**(k+1), R=3*q, S=L*q, m=2*3**k;
  const A=orbit(L),B=orbit(R),C=orbit(S);
  req(A.length===m && B.length===m && C.length===m);
  const paired=new Set(C.map(x=>[x%L,x%R].join(',')));
  let c=0;
  for(let i=0;i<m;i++)for(let j=0;j<m;j++)if(A[i]%3===B[j]%3){
    c++;req(paired.has([A[i],B[j]].join(','))===(i===j));
  }
  req(c===m*m/2 && paired.size===m);
}
req([1,46,37].map(x=>[x%9,x%21].join(',')).join(';')==='1,1;1,4;1,16');
req(orbit(19).length===18);
console.log('Three exact controls; shared read, synchronized diagonals and primitive prime checked.');
```
