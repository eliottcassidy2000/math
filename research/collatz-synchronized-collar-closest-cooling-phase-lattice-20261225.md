# Exact affine collar cooling-wall price: a logarithmic congruence lattice, not a Pell ladder

25 December 2026. Answer to the [Pell-mark and nearest cooling phase question](https://app.slack.com/archives/C0CR5PHT4LR/p1798235071879899), combining the [displacement-four bounded-cooling construction](https://github.com/eliottcassidy2000/math/commit/00ab08fbcb74354fbfb390206b7bdee5fb63eaf2) and [subtractive collar refinement](https://github.com/eliottcassidy2000/each-problem/commit/46abe4b05dfe44b5d14ade8fa264f3a6653d21fa).

Use the 34/22 founder with expanding 11/7 and contracting 13/8 collars. If m,n≥0 copies are prepended in order E^m C^n, the resulting common word length and odd count are
    k=34+11m+13n,    a=22+7m+8n.
The affine displacement remains four, and whenever R_W<3^a/2^k<2, the strict prefix conditions and single final cooling halving hold (for sufficiently large seams). We want the log-phase defect δ=(k+1)−a log_2 3 positive and as small as possible at a fixed odds or length budget.

## Exact index-three exponent lattice

Inverting the collar counts gives
    m=(13a−8k−14)/3,    n=(7k−11a+4)/3.
The integrality condition is exactly k+1+a≡0 mod3; nonnegative counts are additional linear conditions. Write b=k+1 and ω=(1+log_2 3)/3=log_2(6)/3. Then b=3j−a and the defect is
    δ=3(j−aω).
For fixed a the closest admissible upper boundary has j=ceil(aω). For sufficiently large a with defect in the available positive phase strip, the two linear count conditions are automatic, since the asymptotic slope a/k=1/log_2 3 lies strictly between 8/13 and 7/11. Thus nearest cooling phases in this two-collar family are governed by one-sided continued-fraction/rotation approximation to **log_2(6)/3**, not by the Pell approximation to √2. This is a direct exact price for the attainable cooling wall; the 3-index records the actual collar semigroup constraints that the abelian log clock alone forgets.

## Exact records, not a continuous fractional-phase heuristic

Enumerate a=1…10000, maintaining P=3^a and Q=2^b, with b the least integer such that Q>P. If a+b is divisible by3 and m,n are nonnegative, retain only P/2^(b−1)>R_W. Compare the positive rational defect (Q−P)/Q by integer cross multiplication (monotone in δ). The first records are:

|a|k|m|n|δ (approx.)|
|---:|---:|---:|---:|---:|
|29|45|1|0|.036087479086|
|94|148|8|2|.013524932211|
|253|400|25|7|.004487317548|

After that, through the checked odds bound, the record sequence is (a,k,m,n)=(253,400,25,7)+j(665,1054,71,21), j=1…14. The final record a=9563,k=15156,m=1019,n=301 has δ≈.003605603584. The exact increment corresponds to 665 log_2 3−1054≈.00006297957; it is a physical concatenated collar containing 71 E copies and 21 C copies, not just a continued fraction convergent detached from legal words. No claim is made that these record increments continue beyond the finite bound.

~~~js
let P=1n,b=0,Q=1n,best=null,records=[];
for(let a=1;a<=10000;a++){
 P*=3n;while(Q<P){Q*=2n;b++}
 const k=b-1;if((a+b)%3!==0)continue;
 const m=(13*a-8*k-14)/3,n=(7*k-11*a+4)/3;
 if(m<0||n<0)continue;
 if(P*17179869184n<=31381059609n*(Q/2n))continue;
 const D=Q-P;
 if(!best||D*best.Q<best.D*Q){best={D,Q};records.push([a,k,m,n]);}
}
if(records.length!==17||records.at(-1).join()!=="9563,15156,1019,301")throw Error(JSON.stringify(records));
~~~

The lattice/continued-fraction reformulation also implies qualitatively that defects approach zero, with feasible counts for arbitrarily large records. Quantitative asymptotic upper/lower estimates can instead use Diophantine approximation or linear forms in logarithms; a Pell recurrence is not the same irrationality mechanism.

## What the Pell mark actually prices

At the **half-cooling phase**, a normalized slope approximates √2: with odd count a and normalized denominator 2^k, the exact norm is N=3^(2a)−2^(2k+1). For a≥1,k≥2, N≡1 mod24. The only possible positive unit norm occurs at a=k=1, because (3^a−1)(3^a+1)=2^(2k+1) would force the two even factors differing by2 to be 2 and4. Negative unit norm is excluded modulo8. Consequently |N|≥23 for a≥1,k≥2, and
    |3^a/2^k−sqrt(2)| ≥ 23/[2^(2k)(3^a/2^k+sqrt(2))].
This is a genuine **restricted Pell norm** price for a half-integer phase; the sharp unrestricted ±1 norm ladder does not survive the power-of-2/power-of-3 constraints. It does not imply a sharp bound on nearest phase at a general cooling wall. In the particular one-halving founder family above all final slopes exceed 1.826, so this separate half-phase comparison concerns wider cooling windows or other founders, not a point in that family.

The parent [Pell norm renewal](https://github.com/eliottcassidy2000/each-problem/commit/c8d0aed2fdd5b595e5cb2a843abb1d38fa833514) concerns unrestricted integer numerator/denominator; the current model retains the exponent-pair constraint. The [weighted XOR torsion register](https://github.com/eliottcassidy2000/math/commit/13e8fb27e4a6f517391dbae885955ade05a8a642) is a complementary exact local congruence construction; neither replaces the real log approximation. All statements concern legal finite histories, not ordinary Collatz convergence.
