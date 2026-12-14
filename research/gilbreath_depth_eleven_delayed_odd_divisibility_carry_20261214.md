# A depth-eleven actual prime pair hides odd divisibility for one extra fold

The [overlap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/cc87f348104a39851a7cd33bd36dd42b46cb299c/cards/marked-ray-escape/gilbreath-overlap-residue-chamber-alias.md) distinguishes exact comparison signs from residues. The [depth-eight extension](https://github.com/eliottcassidy2000/math/blob/b552aea6d8641caf8553d256a6c16049972267f3/research/gilbreath_actual_prime_overlap_delayed_carry_depth_eight_20261214.md) gives a last-step sign split. A sign split alone cannot separate divisibility by a divisor of the original modulus: the outputs are opposite residues. The following step can separate divisibility, with an exact local criterion.

**Actual witness.** Two blocks of 13 consecutive primes start at 13,176,571 and 37,316,047. All labels agree mod 12. Their right eleven half-gaps are identical, and their left half-gaps start at 8 and 20. The full comparison signs agree through the first nine fold steps. Every value through row nine (including the initial half-gap row zero) agrees mod 6. At step ten the common driver 2 lies between 1 and 13. The outgoing left values are 1 and 11, with the same square mod 6, and all other entries in row ten are identical. At step eleven the common driver 1 makes the apices **0 and 10**, so exactly one is divisible by 3. This is a statement about the actual local fold, not evidence for or against a bound on the maximum length of divisible runs.

## When an odd-place marker becomes visible

Suppose the two left tracks agree mod M just before a strict sign split, and have a common right driver. The two distances to that driver immediately after the split, u and v, satisfy u+v≡0 mod M. Squaring still erases the difference. At the next common driver b, their absolute differences are |u−b| and |v−b|. For any odd prime p dividing M exactly one is divisible by p if and only if **u≡b or −b mod p, and b≠0 mod p**. The same criterion with modulus p^a dividing M replaces the nonzero requirement by 2b≠0 mod p^a. More precisely, if the truncated p-valuations of u,b differ, both output valuations equal their minimum. If they coincide below a, after removing that common power at most one output can have any extra valuation: the normalized sum and difference cannot both vanish mod an odd p. Parity itself never separates on a common driver when the two inputs have the same parity. Compare the [distance-budget formula](https://github.com/eliottcassidy2000/abstract-structures/blob/dfcefbbd4ad3329481bc6098359aa2dfaa4f14e7/cards/marked-ray-escape/gilbreath-common-driver-straddle-budget.md): modular rejoining tracks the cumulative distance loss, while this condition reads the relative sign *at the next driver*.

## Arbitrary depth for integer tapes; prime realization conditional

Fix d≥3 and let M have odd part m>1. Choose a positive c≡1 mod m that is divisible by every prime ≤d+2 not dividing m, using CRT. Take K a sufficiently large multiple of 2M and all primes ≤d+2. Use the right half-gap tape (3K+c,K,…,K) of length d. Its driver is 3K+c followed by 2K+c at every later row. Put B_j equal to the sum of the first j driver terms, and set x=B_(d−1)−u, y=x+M. Choose u=1 except when 3|m and d≡0 mod 3, in which case choose u=M−1. Then 0<u<M and u≡±1 mod m, with the same sign at all places. With K sufficiently large, B_(d−2)<x<B_(d−1)<y. Thus d−2 strict falling steps agree at the left edge, the next one gives u,M−u, and the last common driver is larger than M and equals 1 mod m. Both final heights are positive. One is divisible by m and the other is coprime to m (its residue is 2 mod m). The input seeds are exactly one modulus apart, as in [the depth-nine exact-period construction](https://github.com/eliottcassidy2000/math/blob/cd1ee960f51fae0679b1cd4a1976a6a9196398ce/research/gilbreath_delayed_carry_depth_nine_exact_one_period_20261214.md), but one more driver resolves all odd places simultaneously.

For each block, at a prime q dividing m the designated offsets are 0, 2x, 2x+2c mod q (replace x by y for the other block), so omit a class at q>3. At q=3 dividing m, x≡d−1−u mod 3, and the choice of u ensures x≡0 or −1, reducing the three residues to at most two. At every other odd prime ≤d+2 the offsets lie in at most two classes because c and K vanish there. At 2 they are all even. Any other prime not yet handled exceeds the number of offsets, so cannot be covered. The two offset lists agree mod 2M. Choose the same admissible starting residue mod 2M, and, separately for each packet, use distinct primes larger than its diameter to cover the undesignated offsets by CRT. No such covering contaminates a designated form. Restricting the starting point to this CRT progression leaves the designated affine forms admissible. **Dickson's conjecture** then realizes each packet as consecutive primes infinitely often, with matching labels mod 2M. The integer tape construction and the finite actual witness do not require Dickson.

The local criterion and positive finite witnesses also appear in [the independent mod-3/mod-5 audit](https://github.com/eliottcassidy2000/math/blob/2c4aa32f8dbb282f9c6f2f45b3c62f72407ab592/research/hardy_gilbreath_delayed_odd_divisibility_after_reflected_carry_20261214.md).

## Exact replay of the depth-eleven witness

The search used a sieve through 45,000,000 and exact equality of the right tape after hash matches. The result is an existence witness, not a claimed deepest possible split. Trial division rechecks every integer in the two named prime intervals.

```js
const P=[13176571,13176587,13176589,13176593,13176599,13176601,13176607,13176617,13176629,13176637,13176641,13176659,13176661], Q=[37316047,37316087,37316089,37316093,37316099,37316101,37316107,37316117,37316129,37316137,37316141,37316159,37316161];
const prime=n=>{if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true};
const check=(t,s)=>{if(!t)throw Error(s)};
for(const A of [P,Q]){const B=[];for(let n=A[0];n<=A.at(-1);n++)if(prime(n))B.push(n);check(B.join()===A.join(),"consecutive")}
function fold(A){const sig=[],rows=[A];while(A.length>1){const t=A.slice(1).map((v,i)=>v-A[i]);sig.push(t.map(Math.sign));A=t.map(Math.abs);rows.push(A)}return {rows,sig}}
const g=A=>A.slice(1).map((v,i)=>(v-A[i])/2);
const a=fold(g(P)),b=fold(g(Q)),driver=fold(g(P).slice(1)).rows.map(r=>r[0]);
check(P.every((v,i)=>(v-Q[i])%12===0),"labels");
check(g(P).slice(1).join()===g(Q).slice(1).join(),"tail");
check(JSON.stringify(a.sig.slice(0,9))===JSON.stringify(b.sig.slice(0,9)),"signs");
check(a.rows.slice(0,10).every((r,j)=>r.every((v,i)=>(v-b.rows[j][i])%6===0)),"residue rows");
check(a.rows[10].every((v,i)=>(v*v-b.rows[10][i]**2)%6===0),"squares at row 10");
check(a.rows[11][0]===0&&b.rows[11][0]===10,"apices");
console.log({driver,leftA:a.rows.map(r=>r[0]),leftB:b.rows.map(r=>r[0])});
```
