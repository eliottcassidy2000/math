# The two orientations of 65 give a genuine purely quartic CRT trade

[Hadamard's cubic trade](https://github.com/eliottcassidy2000/math/blob/10d49251ea1b6b7d3f6f49d09a4f226c7ba7c8bc/research/hadamard-gilbreath-crt-pure-cubic-prime-trades.md) keeps two moments fixed. Here **four genuine primes can replace four others while leaving the first three reciprocal moments exactly fixed**. The raw score difference is purely quartic with no higher terms. Its seed is the first integer with two representations by distinct positive square pairs:

    65=1²+8²=4²+7².

Reflect both pairs about 9. This gives A=(1,8,10,17), B=(2,5,13,16). The first, second and third power sums agree, namely 36,454,6426. Their products are 1360 and 2080. In general, the four reflections m±a,m±b of two radii with a²+b² fixed preserve the first three moments for any center m: cancellation of odd centered powers proves it directly. The product difference is the difference of a²b². This is a concrete use of the [45-degree two-orientation cut](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) rather than treating an equal sum of squares as numerical resemblance. Below 65, enumerate a<b with a≥1,b≤7; there are no double representations of this kind. The repeated-radius representation of 50 is not a four-slot trade of distinct weights.

Set L=17680 and k=1689772. Use reciprocal weights A/(kL) and B/(kL), i.e. primes of the form 27+kL/w. The two genuine banks are

    A: 29875168987, 3734396147, 2987516923, 1757362907
    B: 14937584507, 5975033819, 2298089947, 1867198087.

They are disjoint and all exceed the old saturated block. Primality is certified by division up to the square root below. The linear forms are locally admissible: at p≤7 the verified witness avoids zero in every form, and p>8 cannot be exhausted by eight forbidden residues (no form has constant 27 and zero slope modulo 3, as all coefficients L/w are units modulo 3). This would give infinitely many such scales under the prime-tuples conjecture; only the displayed one is asserted here.

## Exact score difference and sign near the crossover

Let P_j=∏(1−jx) over any common background disjoint from these eight primes. In G=−1+4P₁−4P₂+P₄ with the corresponding new factors appended, the exact B-minus-A difference is

    720 (4P₁−64P₂+256P₄)/(kL)^4.

Indeed e₁,e₂,e₃ agree by Newton's identities, and the j⁴ term of the four-slot product is e₄. Equivalently the fourth power sum of B is 2880 smaller than that of A by the same identities. There is no truncation in this formula. If the common background has all weights ≤1/362 and total mass between 0.88 and 0.89, then P₁<5/12 and P₄<3/100 by 1−u≤exp(−u). Also log P₂≥−2·0.89/(1−2/362)>−log 6, so P₂>1/6. The coefficient is strictly negative. Thus the trade with the larger fourth moment wins on the entire indicated crossover band. This supplies a genuine fixture for the [fourth-order read](https://github.com/eliottcassidy2000/math/blob/1789c71223c33b5bbaf98a46da3052ac370a8c92/research/euler-gilbreath-crt-mass-marked-fourth-read.md), with no claim that these are alternative maximizing prefixes.

## Exact replay

```js
const A=[1,8,10,17],B=[2,5,13,16],L=17680,k=1689772;
const e=(w,r)=>{const E=Array(r+1).fill(0);E[0]=1;for(const x of w)for(let j=r;j>=1;j--)E[j]+=x*E[j-1];return E};
const pow=(w,j)=>w.reduce((z,x)=>z+x**j,0);
for(let j=1;j<=3;j++)if(pow(A,j)!==pow(B,j))throw Error("moments");
if(e(B,4)[4]-e(A,4)[4]!==720)throw Error("fourth");
const expect=[29875168987,3734396147,2987516923,1757362907,14937584507,5975033819,2298089947,1867198087];
for(const [i,w] of [...A,...B].entries()){
 if(L%w)throw Error("denominator");
 const n=27+k*(L/w);if(n!==expect[i]||n%2===0)throw Error("candidate");
 for(let d=3;d*d<=n;d+=2)if(n%d===0)throw Error("composite "+n);
}
const reps=new Map;
for(let a=1;a<=8;a++)for(let b=a+1;b<=8;b++){
 const n=a*a+b*b;if(n>65)continue;
 reps.set(n,(reps.get(n)||0)+1);
}
if([...reps].filter(([_,c])=>c>1).map(a=>a[0]).join()!=="65")throw Error("smallest radius");
```
