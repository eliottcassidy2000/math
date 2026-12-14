# A direct divisor and its companion cannot both have count one

The [minus-phase prescription](https://github.com/eliottcassidy2000/abstract-structures/commit/47cdee7ce4d4ab383f2867e0f17a58d875dc71b4) leaves collision rows open. Here is a linked pair with a sharp floor and an exact family. The setting is a fixed denominator row of [Erdős #242](https://www.erdosproblems.com/242), not the least residual problem.

Let d≡3 mod 8 be an odd prime, m=2d+1>17, and P>m be prime with P≡1 mod 16 and P≡−1 mod d and m. Set X=(P+m)/4 and N=PX. Then 2d divides X. Write H(m) for the number of unordered triples with at least one of their denominators equal to X.

## Unconditional floor

The remaining pair is encoded by F and N²/F, where F divides N² and F/N≡−1 mod m; the denominators are (N+F)/m and (N+N²/F)/m. Here gcd(N,m)=1, inversion interchanges the remaining denominators, and no eligible ratio is 1.

Three pairs of eligible centered ratios are represented by
    P, 2d, X/d²,
and their inverses. All are −1 mod m: 2d≡−1, X≡−1/4, and d²≡1/4. Their corresponding F=N·ratio and conjugates really are integer divisors of N² (for the last pair use X/d integral). They are distinct up to inversion except possibly at X=2d³: X/d² is strictly between 1/P and P, and X=d/2 is impossible. Thus H(m)≥3 apart from that possible single collision at P=8d³−m. For d=83,m=167 that integer is 4,574,129=7·653,447, so the bound holds throughout the specified prime phase at this linked pair. It does not require assuming anything about the factorization of X. Dirichlet gives infinitely many primes on this phase.

## A forced box with an exact count

Suppose further that X=2d Q^a L^e T, where Q,L,T are distinct primes outside {2,d,P}, Q≡1, L≡−1 mod m (zero powers may be omitted). Then, exactly,
    H(m)=(2a+1)·(15e/2+3)             if e is even,
    H(m)=(2a+1)·(15(e−1)/2+11)        if e is odd.

Indeed T≡(−1)^e/4 mod m. The centered exponents x,k,l,z on P,2,d,T are each −1,0,1; y on L ranges from −e to e. The residue equation is
    2^(k−l−2z) (−1)^(x+l+y+ez)=−1 mod m.
The power exponent is in [−4,4], and 2^j≠±1 mod m for 1≤j≤4 because m>17. Thus k−l−2z=0. The five solutions are (k,l,z)=(-1,-1,0),(0,0,0),(1,1,0),(1,-1,1),(-1,1,-1). Among them l+ez is odd four times when e is even and twice when e is odd. Counting x+y on the remaining parity classes gives 15e+6 and 15e+7 eligible ratios, respectively, before the independent Q multiplicity 2a+1 and division by two. In particular the companion core starts 3,11,18,26,33,41; it is not the arbitrary-positive-count spectrum of an isolated minus-phase row. This subset of companion counts is sufficient, not claimed exhaustive beyond the displayed factor model.

## Infinitely many paired examples under Dickson, and an unconditional seed

Fix d=83,m=167. Under Dickson, for every positive count at residual 83 and every companion count in the displayed formula, infinitely many primes P realize that pair. On the base row X_83, prescribe private prime powers for the isolated-row construction with residues +1 and −1 mod 83, such that the base count is the desired integer. On X_167, prescribe private powers as above. Choose all private primes distinct and greater than 167, possible by Dirichlet. Impose P≡1 mod 16 and P≡−1 mod 3,83,167; lift the 83 congruence so that v_83(P+167)=1. At each private prime fix the valuation requested at its row, then one further digit to make the normalized cofactor a unit. The other row is nonzero modulo that prime because the offsets differ by 84. Take the affine triple consisting of P and both stripped cofactors. At 2 both normalized rows are odd; at 3 all three forms are units; at 83 and 167 the stipulated restrictions make the forms units; private primes are covered by the valuation conditions. Any other prime exceeds 3 and excludes at most three residues. Thus the triple is admissible. [Dickson's conjecture](http://oeis.org/w/images/2/22/A_new_extension_of_Dirichlet%27s_theorem_on_prime_numbers.pdf) supplies simultaneous primality, not used elsewhere in the note. This phase uses P≡−1 mod 3, **not** the hard P≡1 mod 840 progression.

Finite seed: P=117014561, X_83=29253661 prime, X_167=2·83·176227, with 176227 prime. Counts **(1,3)**, verified by trial division and direct divisor enumeration below. In particular the shifted companion floor is attained.

```js
const p=117014561n;
function prime(n){for(let t=2n;t*t<=n;t++)if(n%t===0n)return false;return n>1n;}
if(![p,29253661n,176227n,83n,167n].every(prime))throw Error("primality");
for(const [m,f,w] of [[83n,[29253661n],1],[167n,[2n,83n,176227n],3]]){
  const X=(p+m)/4n,N=p*X;
  if(f.reduce((a,b)=>a*b,1n)!==X)throw Error("factors");
  let D=[1n];for(const t of [p,...f])D=D.flatMap(z=>[z,z*t,z*t*t]);
  const A=D.filter(F=>F<N&&(F+N)%m===0n);
  if(A.length!==w||A.some(F=>(N+N*N/F)%m!==0n))throw Error("row count");
}
```

The structural distinction is forced factors versus optional factors. The compulsory 2,d coordinates are tied along k−l=2z, instead of behaving as independent count multipliers. Compare the archive's [paired two-face selector and collision tax](https://github.com/eliottcassidy2000/math/blob/c9e52fc45acbffde69eb91f7c450448bd5bea86f/01-canon/theorems/THM-3262-joint-two-face-selector-bit-pareto-threshold-policy-and-signed-collision-tax.md), where retaining overlap also changes the feasible counts. This is an analogy in proof organization, not an arithmetic implication.


## Hard progression: the counts (2,6) are absolute floors, with no exact-valuation hypothesis

Combine the forced-factor comparison in [Ramanujan's exact 11/23 box](https://github.com/eliottcassidy2000/math/commit/04edb03cbae05e4ba88de0a349183ecb9b4f0b2b) with the following collision check. Assume P≡1 mod 840 and P≡−1 mod 11 and 23. The single progression is P=170521 mod 212520, with no conditions on *exact* valuations. At residual 11 write X_11=3V. Both P and V read −1 mod 11, and 1<V<P, so there are at least two distinct triples.

At residual 23 write X_23=66U. Here U≡2 mod 23 even if U shares factors with 66. Take all ratios P^x 2^k 11^l 3^j U^z with x,k,l,j,z in {-1,0,1}. Each is a valid centered divisor ratio because 66U is the product of the four allowed coordinates, regardless of overlap. They read −1 exactly on k−l−3j+z=0 and x+l odd. The exponent lies in [-6,6], while 2 has order 11 mod 23. At j=0 there are 7 (k,l,z) choices, with l even in 3 and odd in 4; at j=±1 there is one each, both with l odd. Thus 3·2+6·1=12 ratios before taking inverses.

All 12 ratios are distinct, even though U can share factors with 66. An equality first forces the P exponent to agree: 1<U<P and P is coprime to 66. If the U exponent also agrees, unique factorization in 2,3,11 makes the remaining exponents agree. Otherwise U is supported only on 2,3,11 and U≤66², since the differences of all the exponents are in [-2,2]. But U≡646 mod 805, and the only candidates ≤66² are 646,1451,2256,3061,3866. Removing all 2,3,11 factors leaves 323,1451,47,3061,1933, respectively, never 1. This proves at least six distinct unordered triples across the **entire** hard collision phase, not just the prescribed valuation stratum. The seed 32261041 in the linked proof attains (2,6), so both absolute floors are sharp. There is no prime-tuple conjecture in this floor proof.
