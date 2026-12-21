# A forced signed guard makes distinct exponent axes pay separately

The [covered-address concept](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/sierpinski-78557-covered-address-versus-cellular-clock.md) distinguishes a named guard from an XOR trace. The [one-axis trie bound](https://github.com/eliottcassidy2000/each-problem/blob/4e243e86bf09df7601a22269896a654db2b32060/sierpinski-78557/marked-exponent-trie-and-fractal-cover-readout.md) counts sibling classes along one prime-power factor of a forced order. Here the witnesses on *all* axes can be chosen simultaneously and cannot share a guard. This strengthens Hadamard's [complete divide-72 finite sector](https://github.com/eliottcassidy2000/math/blob/5810968c8c814d3dea3ae777c0168baef01c3115/research/hadamard-dec21-paper-packet-replays-and-finite-bridges.md) for one of its near misses without treating a failed wheel as a prime witness.

Suppose k+2^m=p is prime, put e=−m, and write d=ord_p(2)=∏ r^a. Every finite prime cover of k·2^n+1 has at least

    1 + Σ_(r^a exactly dividing d) a(r−1)

distinct prime guards. In particular, 22,699's single missing phase 46 modulo 72 is the reduction of e=−26; *any* finite cover of 22,699 needs at least 1,794 prime guards, not just a period larger than 72.

## Simultaneous CRT proof

Let L be the least common multiple of the orders in a supposed cover. A finite cover extends periodically to all integer exponents. At e a covering prime divides k+2^m, hence only p can cover e. It is mandatory and d divides L. Translate the Cartesian CRT coordinates of Z/L by e so the distinguished point is zero.

For each r^a exactly dividing d, and for j=0,...,a−1 and u=1,...,r−1, take a witness whose r-component is u r^j modulo the full r-power in L and whose every other prime component is zero. It lies outside the class of p. A guard has a direct-product congruence class in these CRT coordinates. If it covers one witness on each of two different axes, its conditions in every coordinate permit zero, because one of those two witnesses has zero in that coordinate. It would then cover the distinguished point, impossible for a guard other than p. Nor can a guard cover two distinct witnesses on a single axis: their difference has valuation min(j,j') (or j if j=j' and their nonzero digits differ). The guard's r-power condition would then be too shallow to exclude zero, and all other conditions also permit zero. So each witness costs a different guard.

In fact the guard charged to a witness u r^j must have order divisible by r^(j+1). Thus one may charge arbitrary specified subsets of the axes and depths injectively, when a common forced origin exists. This does not add counts from unrelated origins. In the abstract product of residue trees the bound is sharp: use the marked box of modulus d and one pure r-adic slab per off-ray sibling. Real primes need not supply labels for these abstract slabs.

## Applications to known signed addresses

The signed addresses and forced orders are inherited from [Littlewood's period obstruction](https://github.com/eliottcassidy2000/math/blob/98fe39706aa44fe585cdf4221a7334fabf125f61/research/littlewood_sierpinski_signed_cover_period_obstructions_20261213.md); the simultaneous guard count is new here. The [PrimeGrid/Seventeen or Bust candidate context](https://t5k.org/glossary/page.php?sort=SierpinskiNumber) concerns actual positive prime terms, a different question.

| k | m | forced p | ord_p(2) | Number of guards at least |
|---:|---:|---:|---|---:|
| 21,181 | 28 | 268,456,637 | 2²·7·9,587,737 | 9,587,745 |
| 22,699 | 26 | 67,131,563 | 2·83·283·1,429 | 1,794 |
| 24,737 | 17 | 155,809 | 2⁴·3²·541 | 549 |
| 55,459 | 14 | 71,843 | 2·17·2,113 | 2,130 |

At the other divide-72 near miss, 39,079, the exposed positive exponent 10 is not prime: 39,079·2¹⁰+1=29·79·17,467, with respective doubling orders 28,39,426. Any finite cover must use at least one of the three at that address. Accordingly a wheel period required to be a multiple of 72 must also be a multiple of at least one of 504,936,5,112. This is an order restriction, not a unique-root count.

~~~js
function prime(n){
 if(n<2)return false;
 for(let x=2;x*x<=n;x++)if(n%x===0)return false;
 return true;
}
function pow(a,b,n){
 let x=1n,y=BigInt(a),m=BigInt(n);
 for(let e=b;e;e=Math.floor(e/2)){if(e%2)x=x*y%m;y=y*y%m;}
 return x;
}
for(const [k,m,p,fs,count] of [
 [21181,28,268456637,[2,2,7,9587737],9587745],
 [22699,26,67131563,[2,83,283,1429],1794],
 [24737,17,155809,[2,2,2,2,3,3,541],549],
 [55459,14,71843,[2,17,2113],2130]
]){
 const d=fs.reduce((a,b)=>a*b,1);
 if(k+2**m!==p||!prime(p)||fs.some(r=>!prime(r))||
    pow(2,d,p)!==1n||fs.some(r=>pow(2,d/r,p)===1n)||
    1+fs.reduce((a,b)=>a+b-1,0)!==count)throw Error(k);
}
~~~

A cover, if it exists, may be arbitrarily large; a Sierpiński number need not a priori have a finite cover at all. Neither bound asserts primality at any positive exponent of the four rows, nor settles the least multiplier.
