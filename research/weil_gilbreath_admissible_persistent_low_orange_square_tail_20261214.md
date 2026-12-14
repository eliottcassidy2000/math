# A quadratic prime-wheel model preserves a height-three Gilbreath origin indefinitely

Use normalized half-gaps and the absolute-difference triangle. Following the larger parent through a positive cell gives its unique origin. [Euler's orange budget](https://github.com/eliottcassidy2000/abstract-structures/blob/d326a42a28101cfa687ecb8b177b8125ced825f2/cards/marked-ray-escape/gilbreath-boundary-residue-rise-budget.md) implies that a height-three seed can keep height at least two only by skipping at most one height-one sibling and otherwise zeros. Since every top half-gap is positive, that height-one sibling must be skipped at the first step. Any height-two seed dies in one step.

## Exact local admission criterion

For integers b,d>0 write a=b+d. Consider the infinite model tape

    (a,a,b,b+d,b+2d,b+3d,…).

The first difference row is (0,d,d,d,…). The second is (d,0,0,…), and every later row agrees with the second. Its persistent leftmost cell originates at the second a; it first skips b and otherwise only zeros. In particular b=1,d=2 preserves a height-three origin forever at height two. This concerns the left edge of the chosen tape, not the actual left edge starting at 3.

The even prime offsets of its top are

    0, 2a, and Q(j)=4a+d j²+(2b−d)j  for j≥0.

An infinite offset set is called locally admissible if it misses at least one residue modulo each prime. Equivalently, every finite prefix is admissible, since a finite residue field could be covered only by finitely many witnesses. For this family the exact criterion is

1. Every odd prime divisor of d divides b.
2. If 3 does not divide d, b ≡ −d mod 3.

Proof. At 2 all offsets are even. At an odd q dividing d the tail is linear: it exhausts the field if b is nonzero mod q, otherwise all offsets are zero. At q not dividing d the tail alone has (q+1)/2 residues by completing the square. Adding 0,2a cannot exhaust the field when q≥7. At q=3 or 5 put t=b/d and divide the offsets by d. The full residue set is

    {0,2(t+1)} ∪ {4(t+1)+j²+(2t−1)j : j∈F_q}.

At 3 the sets for t=0,1,2 are respectively {0,1,2}, {0,1,2}, {0,2}. At 5 all five input ratios miss a residue (see replay). This proves the classification. For the low seed b=1,d=2, the offsets are 0,6 and 12+2j², and the missing residues include 1 mod 3 and 3 mod 5. This is a literal square-class constraint, not a numerical analogy.

An equivalent geometric proof viewpoint: the top half-gap ray has constant slope, so its integrated positions have quadratic profile. Attaching two equal gaps to that ray adds only two residue points, while changing the second difference from all zeros to a single persistent even spike. Compare [the four-zero figurate carry chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/figurate-four-zero-grid-curried-gilbreath-carry.md), [the growing two-sided admissible tent](https://github.com/eliottcassidy2000/math/blob/0325b82477402c7ebef9c4cd50a150b3e72b20ba/research/ramanujan_gilbreath_two_sided_triangular_ramp_admissibility.md) and [the first order correction to Rule 90](https://github.com/eliottcassidy2000/math/blob/2d340599d0b52224b99f2f2fe0b5d9958f954574/research/weil_rule90_order_cocycle_and_chanpak_dyadic_density_20261214.md): the persistent even spike projects to zero in the entire deep parity diagram.

## What this does and does not show for consecutive primes

For any fixed finite prefix, assign each undesired offset inside its span its own distinct auxiliary prime larger than the span. CRT forces those offsets composite without forcing a required one composite, and the required linear forms on this progression still satisfy admissibility at every prime. **Conditional on Dickson**, all required forms are prime for infinitely many choices of start; they are then consecutive exactly as specified. This proves that local admissibility cannot rule out arbitrarily deep height-three ancestry in moving interior windows. This cannot force a fixed left wall or an actual infinite run. The known consecutive-prime theorem of [Banks–Freiberg–Turnage-Butterbaugh](https://arxiv.org/abs/1311.7003) provides suitable subsets of large tuples, not the required full pattern here.

Unconditionally the earliest forward instance of the prefix extending to j=4 starts at 154067, with seven consecutive primes given by offsets 0,6,12,14,20,30,44. Its successive half-gaps (3,3,1,3,5,7) have a height-two apex at depth five descended from the second 3. The scan below checked starts through the sieve range 15,000,000; the first starts for j=1,2,3,4 are 47,47,557,154067. This is a finite witness away from the fixed red wall.

```js
function scan(N){
const p=new Uint8Array(N+1);for(let q=2;q*q<=N;q++)if(!p[q])for(let j=q*q;j<=N;j+=q)p[j]=1;
const P=[];for(let i=3;i<=N;i+=2)if(!p[i])P.push(i);
const first={};for(let i=0;i+3<P.length;i++){
 if(P[i+1]!==P[i]+6||P[i+2]!==P[i]+12)continue;
 for(let j=1;i+2+j<P.length&&P[i+2+j]===P[i]+12+2*j*j;j++)first[j]??=P[i];
}
return first;
}
function ratios(q){return Array.from({length:q},(_,t)=>new Set([0,(2*(t+1))%q,...Array.from({length:q},(_,j)=>(4*(t+1)+j*j+(2*t-1)*j+q)%q)]).size<q);}

if (String(ratios(3))!=="false,false,true"||ratios(5).some(x=>!x))throw Error("small wheels");
if(JSON.stringify(scan(15000000))!==JSON.stringify({1:47,2:47,3:557,4:154067}))throw Error("first starts");
```
