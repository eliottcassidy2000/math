# A signed-row packing obstruction below Sierpiński's 78,557

This concerns **finite prime-divisor covers**, not whether every candidate has a positive-exponent prime witness. The public [Seventeen or Bust list](https://primegrid.com/forum_thread.php?id=8360) has five unresolved multipliers below 78,557. The known signed-exponent/dual prime witnesses are recorded in [Pomerance's covering-congruences talk](https://math.dartmouth.edu/~carlp/PDF/Covertalk.pdf#page=24) and the [mixed-problem literature](https://www.kurims.kyoto-u.ac.jp/EMIS/journals/INTEGERS/papers/i61/i61.pdf). The new certificate here packs signed tests with pairwise disjoint sets of divisors to lower-bound the size of any finite prime cover.

Let P be a finite set of odd primes such that each k·2^n+1 for positive n is divisible by some member of P. Write L=lcm(ord_p(2):p∈P). For **any integer row j** choose a positive n≡j mod L. A prime in P must then divide the integer F_k(j), where
`F_k(j)=k2^j+1 for j≥0, and k+2^(−j) for j<0`.
For negative j use invertibility of 2 modulo every odd prime. Thus every selected signed row gives a hitting constraint on the prime divisor set of F_k(j). A family of pairwise disjoint divisor sets forces at least that many distinct cover primes. Equivalently, in the bipartite incidence graph of signed rows and primes, these rows have disjoint nonempty neighborhoods. This exact certificate does not assume anything about the prime cover's maximum period, or even that such a cover exists.

| Multiplier k | Signed rows j | Necessary number of cover primes |
|---:|:---|---:|
| 21181 | -40, -36, -35, -28, -20, -10, -4, 20 | 8 |
| 22699 | -26, -18, -15, -10, -2, 10, 12, 22 | 8 |
| 24737 | -41, -29, -25, -19, -17, -16, -9, 7 | 8 |
| 55459 | -36, -26, -15, -14, -6, -2, 10, 22, 26 | 9 |
| 67607 | -37, -21, -13, -10, -9, -5, -3, 11, 27 | 10 |
| 78557 | -33, -28, -17, -9, -1, 15, 17 | 7 |

For 67,607 the last lower bound also uses j=−16389, whose singleton divisor is the published prime 2^16389+67607 ([certificate reference](https://www.primegrid.com/forum_thread.php?id=10236&nowrap=true)). It is larger than every number factored in the displayed short rows. That large primality certificate is cited, not re-run here; the nine short rows are independently verified below. This also forces every finite cover for 67,607 to contain that particular prime. Similarly the four smaller candidate rows −28, −26, −17, and −14 respectively force primes 268456637, 67131563, 155809, and 71843. Their exact multiplicative orders of 2 are 268456636, 67131562, 77904, and 71842 respectively; these orders follow by trial factoring p−1 and modular powers. Thus for each of the first four candidates the cover's global period must be a multiple of the indicated order.

For the positive control k=78557, seven pairwise disjoint test rows show that **no six-prime cover exists**. Selfridge's seven primes suffice, with exponent residues (prime, period, residue):
`(3,2,0),(5,4,1),(7,3,1),(13,12,11),(19,18,15),(37,36,27),(73,9,3)`.
On the 36-cycle every exponent is covered. The smallest positive-exponent term exceeds all seven primes, so this proves compositeness. The five smaller candidates cannot imitate a seven-prime cover. This does **not** rule out larger finite covers or compositeness without a finite cover, and does not prove 78,557 minimal.

## Small exact replay

The rows below are a certificate, not the output of an assumed complete bounded search. All factorizations are obtained by trial division of integers below 2^53. No unverified primality tests are used for the short rows.
```js
const rows = [[21181,[-40,-36,-35,-28,-20,-10,-4,20]],[22699,[-26,-18,-15,-10,-2,10,12,22]],[24737,[-41,-29,-25,-19,-17,-16,-9,7]],[55459,[-36,-26,-15,-14,-6,-2,10,22,26]],[67607,[-37,-21,-13,-10,-9,-5,-3,11,27]],[78557,[-33,-28,-17,-9,-1,15,17]]];
function factors(n) {
  const a=[];
  for(let p=3;p*p<=n;p+=2) if(n%p===0){
    a.push(p); while(n%p===0)n/=p;
  }
  if(n>1)a.push(n);
  return a;
}
for (const [k,js] of rows) {
  const used=new Set;
  for(const j of js){
    const n=j<0?k+2**(-j):k*2**j+1;
    if(!Number.isSafeInteger(n)||n%2===0)throw Error("arithmetic range");
    for(const p of factors(n)){
      if(used.has(p))throw Error("overlapping rows");
      used.add(p);
    }
  }
  console.log(k,js.length);
}
const sec=[[3,2,0],[5,4,1],[7,3,1],[13,12,11],[19,18,15],[37,36,27],[73,9,3]];
for(const [p,d,r] of sec)if(2**d%p!==1||(78557*2**r+1)%p!==0)throw Error("bad stripe");
for(let n=0;n<36;n++)if(!sec.some(([,d,r])=>n%d===r))throw Error("missed exponent");
function pm(a,e,p){let y=1n;for(;e;e>>=1n,a=a*a%p)if(e&1n)y=y*a%p;return y;}
for(const [p,d] of [[268456637,268456636],[67131563,67131562],[155809,77904],[71843,71842]]){
 if(factors(p).length!==1||factors(p)[0]!==p||pm(2n,BigInt(d),BigInt(p))!==1n)throw Error("prime or order");
 for(const ell of [2,...factors(d/(d&-d))])if(d%ell===0&&pm(2n,BigInt(d/ell),BigInt(p))===1n)throw Error("order not minimal");
}
```

Three archive draws guided the checks: [July bounded-denominator Lonely Runner](https://github.com/eliottcassidy2000/math/commit/71aed79be565047a1e16f5188a9d866f3f990f0d) distinguishes a finite certificate family from the unrestricted problem; [September necklace packing synthesis](https://github.com/eliottcassidy2000/math/commit/e39327c896d5913d8e4e3bb847ef90afb02e76dc) suggests proving a capacity bound with mutually incompatible witnesses; [October clock refinement](https://github.com/eliottcassidy2000/math/commit/284871c5f6d533502c078757b3e8b74c4b2c427a2) separates a shared period from the observations seen at each mark. These are methodological transfers, not implications between the original conjectures.

## Combining the small- and large-prime packs

The concurrent [large-prime pack](https://github.com/eliottcassidy2000/math/commit/fa05b585edcf12c02f2e474cc8c1466245391cee) forces respectively 261, 93, 267, 356, and 92 covering primes above one million. These bounds can be added directly to a second packing whose factors are **all at most one million**. The following signed rows give disjoint divisor sets within each multiplier, so the two types of certificates cannot charge the same prime.

| k | Small-prime rows | Small-prime bound | Combined bound |
|---:|:---|---:|---:|
| 21181 | -40, -5, -4, 10, 12, 20, 28 | 7 | 268 |
| 22699 | -21, -18, -10, -8, -2, 10, 22 | 7 | 100 |
| 24737 | -41, -19, -17, -14, -9, -5, 7, 23 | 8 | 275 |
| 55459 | -26, -22, -21, -14, -2, 4, 6, 10, 22 | 9 | 365 |
| 67607 | -21, -13, -9, -5, -4, 1, 3, 11 | 8 | 100 |

Use the existing `factors` routine on these additional rows, checking both pairwise disjointness and `p<=1000000` for every divisor p. This sharpens the certified minimum *size of a hypothetical finite prime bank*, not the candidate exclusions. See also the [independent uniqueness certificate for Selfridge's size-seven bank](https://github.com/eliottcassidy2000/math/commit/1c43c7c909e84dfd76f372d555f170e72f78f9f1).
