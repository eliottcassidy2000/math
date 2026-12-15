# Smith factors of a finite Witt mark bank

The [marked-ray extension theorem](https://github.com/eliottcassidy2000/math/blob/10068d4f51f199996321bac12e013cf92f985ad8/research/witt-simultaneous-height-budgets-exact-marked-ray-criterion.md) gives a decision rule for one supplied tuple. Here is the full quotient group of obstructions for finitely many marks, including composite returns. Individual-coordinate ambiguity can be trivial while the joint quotient is exponentially large.

Use the completed signed integer necklace model, where F_a observes G(an) at every n, and adjacent ghost congruences at p have modulus p^v_p(n). See the [ghost congruences and Frobenius in Hesselholt](https://math.uchicago.edu/~drinfeld/Seminar-2019/Witt_vectors/Hesselholt%20on%20Witt%20vectors.pdf). Fix a finite return bank with at least one integral lift and m distinct invisible marked indices. Subtract one lift; L is the subgroup of Z^m of realizable changes in the marked ghosts. Write the marks on each p-ray as n_1,...,n_r in increasing order. Call the ray exposed if it has a visible index, which must come after every marked index.

**Exact Smith rule.** For each prime p collect:
- from an exposed ray, all exponents v_p(n_i)+1;
- from an unexposed ray, only exponents v_p(n_i)+1 for i<r.

Pad with zeros to length m, then sort the resulting list for each p in nondecreasing order as e_(p,1),...,e_(p,m). The Smith factors of L in Z^m are
```
d_j = product over p of p^e_(p,j)     (1 ≤ j ≤ m).
```
In particular the index is the product of all the listed prime powers. Units d_j=1 are allowed. This gives the exact density 1/product(d_j) of feasible tuples among large boxes for a compatible fixed report. It does **not** locate the nearest feasible tuple in a prescribed small box.

**Proof.** For a prescribed change vector x, an exposed p-ray imposes x_i=0 mod p^(v_p(n_i)+1) at each mark, since the visible boundary value did not change. Those conditions already enforce every internal chord. For an unexposed p-ray, the only conditions are x_(i+1)−x_i=0 mod p^(v_p(n_i)+1) for i<r. They suffice by the marked-ray CRT extension theorem: unmarked points are filled in increasing order using the next prescribed point along a ray and the previous already-filled point, with the moduli nested. Composite banks still give finitely many relevant primes because a forward ray can reach a visible index only along a prime dividing one of the finitely many multipliers; marked-only forward rays have prime-power ratios of two marks. Thus the exact tuple condition splits over finitely many primes.

On an unexposed p-ray apply a unimodular change to (x_r, x_2−x_1,...,x_r−x_(r−1)). This diagonalizes all the p-constraints on that ray, independent of the other rays. Exposed rays are already diagonal. Therefore the finite p-primary quotient consists of one cyclic factor for each listed exponent and no others. Applying CRT to the finite collection of reduced coordinates gives a surjection onto the product of all these quotients, with kernel L. Sorting the p-primary exponents and multiplying columns is the invariant-factor decomposition.

## Invisible-to-marginals Boolean divisor cube

Pick r distinct primes with product N and mark every divisor of N. Use one return at q_1 q_2 for two distinct primes outside the cube (or no returns). No ray containing a mark is exposed, since changing one prime on a mark cannot supply both outside primes. Every individual ghost change is arbitrary, by the [single-coordinate precision theorem](https://github.com/eliottcassidy2000/math/blob/6dd96dc162a0c601b5315ad5512937b1adb8a7c2/research/ramanujan_witt_return_exact_hidden_ghost_modulus_20261215.md). But each prime of N gives exactly 2^(r−1) two-mark rays with exponent 1. No other prime gives a multi-marked ray. The joint quotient is therefore (Z/N)^(2^(r−1)), with density N^(−2^(r−1)). At N=6 and return 35 the marks 1,2,3,6 have Smith factors 1,1,6,6. Even perfect one-coordinate freedom gives no estimate of the missing joint volume.

## Dictionary and boundary

The [earlier binary necklace census](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/05-knowledge/results/witt_necklace_s90at.out) distinguishes primitive cycles from all words by the divisor-sum transform. Here the same divisibility addresses support a different exact measurement, the integral cokernel of a marked read. The [marked CRT frieze](https://github.com/eliottcassidy2000/translations/blob/99551dd1eaa6dab6796ef8fff195a1be7765e343/absolute-shtuka/frieze-trace-to-marked-crt-eigenvalue-rails.md) keeps the common labels that individual rail projections can discard. For the [Project 11 problem docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka), the corresponding exact target is the joint quotient for a fixed source coefficient packet before reduction. One cannot assign it these Smith factors without exhibiting the same ray presentation. The calculation does not solve absolute shtuka or nonnegative MC3 cycle division.

## Exact replay

The code enumerates homogeneous feasible residue tuples from *all* chord conditions and boundary conditions and compares their number with the product law, in 2,587 bounded prime slices of small composite banks.
```js
const P=[2,3,5,7,11,13], banks=[[9],[8,9,15],[6,10,15],[35],[12,10],[1],[16,27],[]];
const val=(n,p)=>{let e=0;while(n%p===0){n/=p;e++}return e};
const whole=(n,p)=>n/p**val(n,p);
function test(A,T,p){let groups=new Map();
 for(const n of T){let u=whole(n,p);if(!groups.has(u)) groups.set(u,[]);groups.get(u).push(n)}
 let exps=[];
 for(const ar of groups.values()){ar.sort((a,b)=>a-b);const n=ar.at(-1);let hits=A.some(a=>{let x=n;for(let i=0;i<=8;i++,x*=p){if(x%a===0)return true}return false}); if(!hits)ar.pop();for(const h of ar)exps.push(val(h,p)+1)}
 let E=Math.max(0,...T.map(n=>val(n,p)+1)), M=p**E;if(!exps.length||M**T.length>50000)return 0;
 const unary=T.map(n=>{let x=n;for(let i=0;i<=8;i++,x*=p)if(A.some(a=>x%a===0))return p**(val(n,p)+1);return 1});
 const chords=[];for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++)if(whole(T[i],p)===whole(T[j],p))chords.push([i,j,p**(val(T[i],p)+1)]);
 let count=0;for(let a=0;a<M**T.length;a++){let z=a,X=T.map(()=>{let d=z%M;z=(z-d)/M;return d});if(X.every((v,i)=>v%unary[i]===0)&&chords.every(([i,j,d])=>(X[i]-X[j])%d===0))count++}
 if(count*p**exps.reduce((a,b)=>a+b,0)!==M**T.length)throw Error(JSON.stringify({A,T,p,count,exps}));return 1}
let checked=0;for(const A of banks)for(let a=1;a<=9;a++)for(let b=a+1;b<=12;b++)for(let c=b+1;c<=13;c++){let T=[a,b,c];if(T.some(n=>A.some(k=>n%k===0)))continue;for(const p of P)checked+=test(A,T,p)}
console.log({checked});
```
