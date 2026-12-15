# The 35-lane certificate has one genuinely fourth-order coordinate

Sources: [Hadamard’s optimal 35-lane witness](https://github.com/eliottcassidy2000/math/blob/0856bbcf1d56b75bc86128cbe5d3acb1b0751ca4/research/gilbreath_pascal_35_lane_information_optimum_20261214.md), [the figurate carry axes](../05-knowledge/results/carry_prime_axes_simplex_polygonal_local_global_pollock_20261208.md), [the Fermat clock atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fermat-bott-clock), and [the verified Selfridge and Fermat covering banks](https://www.cs.uwyo.edu/~ruben/static/pdf/sierpinski.pdf).

## The literal lane test

The 35 selected lanes all have the two address bits in S=40 set, leaving seven free bits. The rank of evaluation on the 35 selected addresses, for Boolean polynomials of total degree at most d, is:

| d | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| rank over F₂ | 1 | 8 | 25 | 34 | 35 |

For degree exactly three (evaluate only the 35 squarefree cubic monomials), the rank is 20. Degree at most three has **exactly one** relation. It XORs the evaluations at 248–255 and 504–511. This is the coordinate 4-face with base 248 and axes 1,2,4,256. A polynomial below degree four has zero XOR on this face (each monomial omits at least one of its four free coordinates). The monomial on all four axes, mask 263, has XOR 1. Row reduction below proves uniqueness. This is invariant under affine changes of the seven free address coordinates when the family is degree **at most** three.

For the actual prime tape in the witness, the XOR on that 16-lane face is **1**. Thus the lane labels themselves cannot be represented by any degree-at-most-three Boolean polynomial in the retained address bits, and they can be represented at degree four. This is an exact finite obstruction to a cubic-only address model, not a claim that another optimal query set must have the same obstruction. It neither changes the 560 raw-bit bound nor gives Gilbreath’s wall.

## What transfers to Fermat and what does not

For the first five Fermat primes F_j (j=0,…,4), the order of 2 is 2^(j+1). If F_j is active for K·2ⁿ+1, it selects one residue class modulo that order. As a Boolean function of the exponent bits this is a product of j+1 bit literals, of exact degree j+1. So the 257 channel uses the **same fourth-order face parity test**. On its 16 phase positions a single marked residue has odd total XOR, while any cubic Boolean polynomial has even total XOR. This does not identify the 16 lane addresses with 16 particular exponents or transfer the actual prime labels to a factorization.

The first five Fermat primes cover at most 31 of 32 phases, for any K. Equality requires the five classes to be present and disjoint. At each level the next class takes one half of the surviving dyadic branch, leaving a single class modulo 32. There are exactly 32 such itineraries, indexed by that final missing residue. Every itinerary can be prescribed by CRT in K.

With the five fixed classes covering 31/32, two additional distinct primes can close the remaining progression only if they are the two factors of F₅: 641 and 6,700,417, with opposite relative phases. Indeed on n=r+32j an active prime of doubling order d covers one class with period d/gcd(d,32). A period of one means d divides 32, which would already put the prime among the five factors of 2³²−1. Thus two new channels must both have period two on the tail by counting density. This forces d=64 and hence exactly these two factors of 2³²+1, both of order 64. Conversely CRT realizes either assignment of the two halves. There are 64 classes modulo 2⁶⁴−1 in this optimal-tail model; choose a positive odd representative larger than the cover primes. For example K=12576017419215635147 gives the disjoint residues 0 mod 2, 1 mod 4, 3 mod 8, 7 mod 16, 15 mod 32, and 31 and 63 mod 64, respectively. The classical seven-prime Fermat-bank construction is not new; the counting, forced two-prime completion in this conditional model, and fourth-order comparison are the point here.

At K=78,557, only 3 and 5 among the first five Fermat primes are active. They leave n≡3 mod 4. On that remaining column of the CRT table (mod 4)×(mod 9), the other Selfridge primes cover by the following **odd** phases: 7 covers n≡1 mod 3; 13 covers n≡2 mod 3; 19 covers n≡6 mod 9; 37 covers n≡0 mod 9; 73 covers n≡3 mod 9. These partition the nine phases **on this remaining column**. There can be overlaps off that column. Thus 78,557 closes the binary gap with an odd-cycle register instead of further binary splitting. This is distinct from the earlier [width-36 Rule 90 result](sierpinski_78557_rule90_width36_clock_20261213.md): the marked divisor clock really has period 36, not the Rule 90 impulse’s eventual 28.

## Dimension and cycle axes: exact equalities, not a label identification

Tetrahedral T(n)=C(n+2,3) and pentagonal P₅(n)=(3n²−n)/2 differ by n(n−1)(n−5)/6. At n=5 they agree at 35. Exactly 35 degree-three squarefree monomials occur in seven Boolean directions, but the rank test above shows why this count does not give the actual certificate. On the cycle/Moore axis, the degree-two radius-r Moore count is 2r+1, so C₃₅ realizes the equality at r=17, itself the third Fermat prime. For degree 3 the bound jumps from 22 at r=3 to 46 at r=4, and for degree ≥4 it already exceeds 35 at r≥3. At radius two it is d²+1, which is never 35. These identities are useful address counts, but do not equate the 35 vertices, 35 lanes, or 36 exponent phases.

## Replay

```js
const Q=[40,56,104,120,168,184,248,41,57,185,249,42,58,106,122,170,186,250,187,251,252,253,254,255,296,312,504,313,505,506,507,508,509,510,511];
const pop=x=>x?1+pop(x&(x-1)):0, masks=Array.from({length:512},(_,m)=>m).filter(m=>!(m&40));
function rank(test){
 const mon=masks.filter(test), piv=new Map;
 for(const x of Q){
  let a=mon.reduce((r,m,i)=>(x&m)===m?r|(1n<<BigInt(i)):r,0n);
  while(a){const j=a.toString(2).length;if(piv.has(j))a^=piv.get(j);else{piv.set(j,a);break;}}
 }
 return piv.size;
}
if([0,1,2,3,4].map(d=>rank(m=>pop(m)<=d)).join()!=="1,8,25,34,35"||rank(m=>pop(m)===3)!==20)throw Error("rank");
const face=masks.filter(m=>!(m&~263)).map(m=>248|m);
if(face.length!==16||!face.every(x=>Q.includes(x)))throw Error("face");
const sieve=new Uint8Array(110000),p=[];
for(let x=2;p.length<8195;x++) if(!sieve[x]){p.push(x);for(let j=x*x;j<sieve.length;j+=x)sieve[j]=1;}
if(p[8192]!==84047||face.reduce((v,x)=>{for(let q=0;q<16;q++)v^=((p[8192-q*512-x]-1)>>1)&1;return v;},0)!==1) throw Error("actual prime face");
const F=[3n,5n,17n,257n,65537n], A=[...F,641n,6700417n], K=12576017419215635147n;
const divides=(k,n,q)=>(k*(1n<<BigInt(n))+1n)%q===0n;
for(let n=0;n<64;n++){
 const seen=A.filter(q=>divides(K,n,q));if(seen.length!==1)throw Error("disjoint Fermat cover");
 if(n%4===3&&[7n,13n,19n,37n,73n].filter(q=>divides(78557n,n,q)).length!==1)throw Error("odd-clock partition");
 if(F.some(q=>q>5n&&divides(78557n,n,q)))throw Error("extra Fermat color");
}
```
