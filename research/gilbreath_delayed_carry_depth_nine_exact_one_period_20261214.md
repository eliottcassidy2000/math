# Eight shared comparison rows on actual primes, and sharp one-period delayed carry

The depth-eight [actual-prime overlap alias](https://github.com/eliottcassidy2000/math/blob/b552aea6d8641caf8553d256a6c16049972267f3/research/gilbreath_actual_prime_overlap_delayed_carry_depth_eight_20261214.md) extends to depth **nine** at prime-label modulus 12. Moreover, conditional on Dickson, at every depth d≥2 and every modulus M≥3 one can take the two initial half-gaps exactly **one period M apart** and force the separated apices to be 1 and M−1. The first clause is unconditional; neither clause is about the original wall at prime 2.

## Actual witness

These lists are consecutive prime blocks.
```
4685843, 4685869, 4685873, 4685887, 4685893, 4685903, 4685911, 4685917, 4685921, 4685927, 4685953
14608271, 14608309, 14608313, 14608327, 14608333, 14608343, 14608351, 14608357, 14608361, 14608367, 14608393
```
Their entries agree positionwise modulo 12. The two left half-gaps are 13 and 19 and the shared tail is (2,7,3,5,4,3,2,3,13). The cumulative right driver gives B₈=11 and B₉=18. Both left tracks are on the strictly falling side of the comparison for eight complete rows; the right rows are literally equal. The ninth gate gives |13−18|=5 versus |19−18|=1. Thus the top congruence modulo 6 and eight full signed comparison rows miss the next apex even modulo 6.

A search over starting primes up to 35,000,000, with exact shared tails and an all-falling prefix, found this witness among depths 9–13 and periods 6,12,30. No assertion about optimal depths in other models is needed. The listed witness checks by trial division:

```js
const p=[[4685843,4685869,4685873,4685887,4685893,4685903,4685911,4685917,4685921,4685927,4685953],[14608271,14608309,14608313,14608327,14608333,14608343,14608351,14608357,14608361,14608367,14608393]];
const prime=n=>{for(let k=2;k*k<=n;k++)if(n%k===0)return false;return n>=2;};
for(const row of p){
 const s=[];for(let n=row[0];n<=row.at(-1);n++)if(prime(n))s.push(n);
 if(s.join()!=row.join())throw Error("not consecutive");
}
if(p[0].some((n,i)=>(n-p[1][i])%12))throw Error("congruence");
let a=p.map(w=>w.slice(1).map((n,i)=>(n-w[i])/2));
for(let i=0;i<9;i++){
 if(i<9&&a[0].some((v,j)=>(v-a[1][j])%6))throw Error("residue");
 const s=a.map(w=>w.slice(1).map((n,j)=>Math.sign(n-w[j])));
 if(i<8&&s[0].join()!=s[1].join())throw Error("sign");
 if(i===8&&s[0][0]!==-s[1][0])throw Error("last sign");
 a=a.map(w=>w.slice(1).map((n,j)=>Math.abs(n-w[j])));
}
if(a.join()!=="5,1")throw Error("apex");
```

## Prescribe one full period, not a large multiple of it

For any d≥2 and M≥3 let K be an arbitrarily large multiple of 2M and of all small primes ≤d+2. Set the d-entry half-gap tail to (3K,K,…,K). Its drivers are 3K followed by 2K repeated: after each fold, the leftmost 2K is followed by zeros. Thus B_{d−1}=(2d−1)K and B_d=(2d+1)K. Take first half-gaps x=B_d−1 and y=B_d+M−1. They are exactly M apart and satisfy B_{d−1}<x<B_d<y. The first d−1 full comparison rows agree and the final apex values are 1 and M−1.

To realize each pattern by consecutive primes under Dickson, view the desired prime offsets from the first prime. At any odd prime p≤d+2 there are at most two offset classes: the first offset is zero, and every offset starting at the second prime has one common class because the right tail consists of multiples of K. Thus there is an available base residue at p. All offsets are even. At p>d+2, the d+2 named offsets cannot cover the field. For p|2M, both packets have the same classes because y−x=M; choose one common residue mod 2M avoiding all named zeros (at an odd prime at most two forbidden, and at 2 just one). Assign to every unwanted intermediate offset a different prime larger than the full diameter and not dividing 2M, and choose the base by CRT to exclude those offsets without excluding any named offset. After substituting that progression the named linear forms remain admissible at every prime. Dickson gives arbitrarily large consecutive prime realizations with the selected first-prime residue, so the entire label lists agree mod 2M. The two apex residues really differ for M>2. M=2 cannot admit a modular discrepancy from any such pair, since absolute differences commute with reduction mod 2.

The [common-driver straddle budget](https://github.com/eliottcassidy2000/abstract-structures/blob/dfcefbbd4ad3329481bc6098359aa2dfaa4f14e7/cards/marked-ray-escape/gilbreath-common-driver-straddle-budget.md) also yields a clean post-split distinction: with initial separation exactly M, no positive separation after a strict split can be divisible by M. Thus equivalence mod M can return only by true merger, unlike wider initial separations.

Archive transfers: the [curried Zeckendorf boundary](https://github.com/eliottcassidy2000/math/blob/16f44f7a8105bae15ecd1733988075a3006ffb59/05-knowledge/results/curried_euler_zeckendorf_seam_20261209.md) keeps transport as a function of the incoming mark; the [hexagonal covering clearance](https://github.com/eliottcassidy2000/math/blob/d01811f37d5567bc00c7d320541b5b939fb9a740/07-reflections/the-covering-min-is-a-slow-fast-balance-in-the-hexagonal-lattice-opus-S253.md) suggests retaining distance to the next wall; the [doubled integral apex seam](https://github.com/eliottcassidy2000/math/blob/f10198c5fa188bb69730b3e7efecb4bc7ccb1d87/research/gilbreath_depth_three_integral_wall_types_sharp_degree_eight_20261214.md) distinguishes a local comparison from all lifted residue data. Neither the analytic clearance nor the arithmetic wall ideal is being claimed as equivalent to a prime-gap observation.
