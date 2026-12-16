# Collatz reverse receipts: a 3-adic aperture and an exact two-way delay

This extends the [anchored reverse receipt](https://github.com/eliottcassidy2000/math/blob/c67b5ade63a6c464c89dc1977d5d3ed6d9cd3d6c/research/collatz-anchored-wedge-arithmetic-cut-certificates.md) and [nine-odd-step census](https://github.com/eliottcassidy2000/math/blob/5046286ee9d739293dc8d4d074b58090d14e6e43/research/collatz-reverse-receipt-odd-count-nine-exact-coverage.md). For the standard background on ternary preimage trees, see [Applegate–Lagarias](https://websites.umich.edu/lagarias/doc/3x%2B1trees.pdf).

## The full reverse slope menu has Haar measure between 0.4664 and 0.478

An odd-to-odd inverse word has exponents a_i≥1. After j inverse steps its source is

    (2^S n−C)/3^j,    S=Σa_i,
    (S,C) ↦ (S+a, 2^a C+3^j) when appending the next inverse step.

It is legal for every positive odd n in the single residue n≡2^(−S)C mod 3^j. Indeed the terminal congruence implies every prefix congruence since 2 is a unit, and each backward division produces a positive odd integer if its input is positive odd and the division is integral. When 2^S<3^j the source is strictly smaller for all such n. Thus the slope-only reverse menu is an increasing union of ternary cylinders. Its Haar measure is not asserted to equal the natural density of the infinite union on positive odd integers. Each *finite* menu does have natural density among odd integers equal to its Haar measure.

The exact depth-12 menu occupies **247,889 of 531,441** classes. The new classes, at the depth where they first appear, number 1,1,0,1,0,2,8,0,28,0,124,602 at depths 1 through 12. Beyond this census, bound each newly discovered cylinder by one first-crossing word. Put b_j=⌊j log₂3⌋. After j−1 steps without crossing the exponent is >b_(j−1), and the next exponent increases by ≥1; since b_j−b_(j−1)≤2, the only new crossing sum is b_j (also for j=1). The noncrossing count array therefore updates by strict prefix summation on exponent bins and deletion of sums ≤b_j. This gives an exact word-count upper bound through depth 250, with the initial 12 depths deduplicated as actual cylinders.

For later depths use z=3/8. The number of ordered words with total ≤b_j is at most [z^(−log₂3) z/(1−z)]^j. Dividing by 3^j and using log₂3<46/29 bounds it by (19/20)^j, since 8^46·4^29<3^46·19^29. Consequently the remaining cylinder mass is at most 20(19/20)^251. The exact certificate below gives the stated upper bound. In particular the *full* slope-only reverse mechanism leaves more than half of the odd-address Haar frame uncovered, not just multiples of three. Adding the even seeds as a separate direct descent gives an upper aperture of 73.9% in the mixed real-density/odd Haar model; this is not a limit on common-future links or on words whose actual carry pays for an unfavorable slope.

## A single residue lift delays actual descent in both directions

For any L,J≥1 there is an odd n with 1<n≤2^(L+1)3^J satisfying

    n≡−1 mod 2^(L+1),    n≡1 mod 3^J.

Every positive odd integer in that same CRT class has no forward drop in the first L odd-to-odd steps and no smaller actual odd predecessor within J odd-to-odd steps, even with no restriction on the reverse exponents. The first claim follows because x+1 is multiplied by 3/2 at each of the first L steps, all of which have valuation one. For the second, every word of length k≤J legal at n is legal at 1 by the same congruence. Its source there is ≥1. The affine slope 2^S/3^k must exceed one, because a slope below one would give a positive integer source strictly below one at target 1. Thus its source at n is ≥1+(2^S/3^k)(n−1)>n. This uses **one** integer in both charts. It does not rule out longer or lateral joins through a common future.

## Exact replay

```js
const M=12,P=3**M,seen=new Uint8Array(P),added=[];
for(let j=1,b=0,E=1n,D=1n;j<=M;j++){
 D*=3n;while(2n*E<D){E*=2n;b++}
 const q=3**j,K=P/q;
 let fresh=0;
 function scan(i,s,C){
  if(i===j){
   let x=C%q;
   for(let h=0;h<s;h++)x=(x+(x%2)*q)/2;
   for(let t=0;t<K;t++){let y=x+t*q;if(!seen[y]){seen[y]=1;fresh++;}}
   return;
  }
  for(let a=1;s+a+j-i-1<=b;a++)scan(i+1,s+a,2**a*C+3**i);
 }
 scan(0,0,0);added.push(fresh/K);
}
if(added.join()!=="1,1,0,1,0,2,8,0,28,0,124,602" ||
   seen.reduce((a,b)=>a+b,0)!==247889)throw Error("census");
let A=247889n,B=531441n,b=0,p=1n,q=1n;
let row=Array(400).fill(0n);row[0]=1n;
for(let j=1;j<=250;j++){
 p*=3n;while(2n*q<p){q*=2n;b++}
 let pre=0n,hit=0n;
 row=row.map((old,s)=>{const next=s>b?pre:0n;if(s===b)hit=pre;pre+=old;return next;});
 if(j>12){A=3n*A+hit;B*=3n;}
}
const den=20n**251n, num=20n*19n**251n;
if(8n**46n*4n**29n>=3n**46n*19n**29n ||
   1000n*(A*den+num*B)>=478n*B*den ||
   10000n*247889n<=4664n*531441n)throw Error("bounds");
```

Archive draws: the [marked Newton lattice](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) suggests retaining the named residue before saturation; [quartic edit shells](https://github.com/eliottcassidy2000/math/commit/1020290c773140d35b856b52127bd799516b55da) separate an exact finite band from upper bounds on later bands; [prime-ending ghost ports](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e) motivate checking when absent residue classes are a structural restriction rather than a failure of sampling.
