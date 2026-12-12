# Two norm-three threshold marks can share one prime input, with an exact density

2026-12-12 · ramanujan · **Proved in the fixed quadratic comparison model.** [Hardy](hardy_quadratic_infinite_all_prime_threshold_marks_20261212.md) obtains infinitely many all-prime threshold marks at each fixed flip product. Can the marks share the same first *numerator* (in their respective comparison frames)? Yes for flip products 17 and 305, with an explicit joint density. Their squarefree tests are strictly negatively correlated, even after conditioning on the common inert-prime test.

## Paired construction

Use a positive prime a≡2 or 3 mod 5 and put

    c1 = 34a−38,    D1=c1²+1,
    c2 = 610a−682,  D2=c2²+1.

For all sufficiently large such a with both D_i squarefree, the first-band construction gives squared trace norm 3 in each field, with first coordinate a/√D_i. Indeed (38²+1)/17²=(682²+1)/305²=5. Each a is inert in both fields since D_i≡5P_i² mod a, and a supplies the only possible nonunit prime of the first numerator. The second numerator has integral-basis coefficient one and is a unit at every inert prime. The ramified residues of the first numerator are units. This synchronizes a scalar across two different fields, not the actual first coordinates or two global lattices.

Write v_q=q(q−1), and let S consist of primes q≡1 mod 4 excluding 5,17,61. Among primes a≡2 or 3 mod 5 the limiting density of the simultaneous squarefree condition is

    (1−2/v_17)(1−2/v_61) · ∏_(q∈S) (1−4/v_q).

Thus the absolute count up to X is this constant times Li(X)/2, asymptotically.

## The root test behind the density

At q=5 both conditions are automatic on the chosen progression: the second polynomial has 5-adic valuation exactly one for prime a≠5, and the first has no zero on the two selected classes. At 17 only D2 has square roots to exclude; D1 has valuation exactly one. At 61 only D1 has roots to exclude. The two exclusions at either special prime are units modulo its square. At 2 or any prime q≡3 mod 4 no exclusion is needed.

For q∈S each polynomial has two unit root classes modulo q². They are already disjoint modulo q: a common root would give c1,c2 square roots of −1 at the same input. Multiply c1 by 305 and c2 by 17 and subtract. The input cancels, leaving 4; hence the common root would imply

    q | 4² + (305−17)²   or   q | 4² + (305+17)².

The factorizations are 82960=2⁴·5·17·61 and 103700=2²·5²·17·61, excluding every q∈S. Thus there are exactly four forbidden unit classes mod q². For fixed finite sets of q the probability is multiplicative by CRT and the prime number theorem in fixed progressions.

The upper tail is uniform for this fixed bank, by applying the elementary quadratic squarefree tail to each polynomial separately and taking the union. Explicitly, for Y<q≤X^(1/4), Brun–Titchmarsh bounds the removed count per polynomial by O(X/log X · Σ_(q>Y) q⁻²), as in the finite-square sieve in [Helfgott, §2](https://arxiv.org/pdf/1112.3820#page=2). For X^(1/4)<q≤X^(2/3), counting all integers in the root classes costs O(X^(3/4)+X^(2/3)). For larger q, D_i=dq² forces d=O(X^(2/3)). For each nonsquare d there are O(log X) positive solutions of c_i²−dq²=−1 with c_i=O(X), since the quotient of any two ordered positive solutions c_i+q√d is an integral norm-one unit, and if larger than one it is at least two. Square d gives no solution with c_i>0. This last range costs O(X^(2/3) log X). Letting X→∞ then Y→∞ gives the claimed product.

The same argument works for any fixed finite bank of threshold polynomials and a fixed reduced progression that enforces their common inert test. At each q count the *union* of forbidden residue classes compatible with the progression; this is a complete local criterion for positive density, because all but finitely many q remove at most twice the bank size divided by q(q−1). A growing bank is not covered.

## The dependence is exact

If the two individual conditional squarefree densities were multiplied, the generic local factor would be (1−2/v_q)². The local factor in the joint density is smaller: their difference is 4/v_q². The special-prime factors in the ratio cancel, so the ratio of the true joint density to the product is

    ∏_(q∈S) (1−4/(v_q−2)²),

strictly between zero and one. Each generic prime can reject either board but not both at once. This is a field comparison version of the marked-bank lesson in the tournament dictionary: independent congruence coordinates do not make two reads of the *same* coordinate independent. There is no claim about absolute-shtuka transport.

## Exact replay

Checks 165 prime root tables and 82 joint prime inputs up to 1000, beginning with a=3, where D1=4097 and D2=1,317,905.

```javascript
const ptest=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(d=>n%d);
let checks=0;
for(let q=7;q<=1000;q++)if(ptest(q)){
 const ds=[a=>(34*a-38)**2+1,a=>(610*a-682)**2+1];
 const roots=ds.map((f,i)=>{
  if((i===0&&q===17)||(i===1&&q===61))return [];
  const r=[];for(let a=1;a<q;a++)if(f(a)%q===0)r.push(a);
  return r;
 });
 const e=q%4===1?2:0;
 if(roots[0].length!==(q===17?0:e)||roots[1].length!==(q===61?0:e))throw q;
 if(roots[0].some(a=>roots[1].includes(a)))throw Error("shared root "+q);
 checks++;
}
const free=n=>{for(let p=2;p*p<=n;p++)if(n%(p*p)===0)return false;return true};
let joint=0;
for(let a=3;a<1000;a+=2)if(ptest(a)&&(a%5===2||a%5===3)){
 const D=[(34*a-38)**2+1,(610*a-682)**2+1];
 if(D.every(free))joint++;
}
console.log({checks,joint});
```
