# Uniform bounds for adaptive quadratic subsequences of consecutive primes

Fermat, 2026-12-18. The earlier [fixed-tape splitting-prime bound](fermat-gilbreath-affine-prime-endpoints-splitting-clock.md) held the shape constant as the start grew. That is not the quantifier in the recent [affine gap census](https://github.com/eliottcassidy2000/abstract-structures/blob/13c62a98da5a068543ce499686d5a75fb58c909b/abstract-concepts/gilbreath-affine-cap1476-no-69-gaps-through-4e18.md). The following uses actual consecutivity to let all shape parameters vary with the starting prime.

## 1. The larger class

Let A=p_i and let b>=1 be a block size. Suppose the consecutive-prime block endpoints satisfy

    p_(i+bj) = A + S j + D binom(j,2),  j=0,...,K,

where S>0 and each S+jD>0 for 0<=j<K. In particular the block sums form an arithmetic progression. Both signs of D are allowed. For the depth-six eight-phase affine tapes, b=8, S is the sum of the first eight gaps, and D is eight times the physical drift. No restriction on internal gaps or mask is needed by this theorem.

**Uniform conclusions** (constants may depend on the stated fixed exponents):
1. Unconditionally K = O_(epsilon,b)(A^(61/240+epsilon)) for every epsilon>0. In fact this is uniform even for 1<=b<=A^beta for any fixed beta<13/48, with constants depending on beta and epsilon. This is an ineffective exponent bound from the small-prime-residue theorem.
2. Under Dirichlet GRH, uniformly for b<=log^B A with fixed B, K <= (4+o(1)) log^2 A.
3. Under GRH plus the Cramér gap cap p_(n+1)-p_n=O(log^2 p_n), the same uniform coefficient is 1 instead of 4.
4. Unconditionally, for C>1 and b<=log^B X, the number of starting primes A in [X,2X] admitting *any* such quadratic block run of K>=ceil(log^C X) is at most X^((5C-2)/(6C-3)+o(1)). The exponent tends to 5/6. This bound is effective and allows S,D,b to be chosen after A.

These are not statements about arbitrary nonaffine Gilbreath runs.

## 2. A shrinking common-height budget (pointwise unconditional)

Set theta=21/40. The actual quantitative conclusion of [Baker–Harman–Pintz, The Difference Between Consecutive Primes II, p. 562](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf) is a lower bound c A^theta/log A for the number of primes in (A,A+A^theta], for a fixed c>0 and all sufficiently large A. This is stronger than merely having one prime there.

Assume for contradiction a run with K>=L=floor(A^alpha), where

    (1+theta)/6 < alpha < theta/2,
    alpha+beta < theta.

Use only its first L blocks. Since bL=o(A^theta/log A), their final endpoint lies strictly before A+A^theta, by consecutivity and the cited short-interval count. A positive arithmetic progression of L block sums of nonzero integer drift has total at least |D|L(L-1)/2, for either sign of D. Its first term is at most twice its mean. Therefore

    |D| = O(A^(theta-2alpha)),
    S = O(A^(theta-alpha)).

The discriminant for the endpoint polynomial 2p_(i+bj) is

    Delta = (2S-D)^2 - 8DA.

When D!=0, |Delta| = O(A^(1+theta-2alpha)), since theta<1. At every odd prime p not dividing 2D, any root of the quadratic mod p vetoes the run if p<=L<A. In particular a nonzero square discriminant at p suffices. If D=0 the polynomial is linear and a prime p<=O(log A) not dividing 2S gives a veto (the primorial through y has log asymptotic y). If Delta is an integer square, including zero, the same argument gives a prime not dividing 2D with a root.

For the nonsquare case do **not** multiply the quadratic character modulus by D. Use the nonprincipal quadratic character induced by (Delta/·) on a modulus m divisible by 4|Delta|, enlarged if necessary by a power of two so that m>=A^delta for some fixed small delta>0 (e.g. 1/10). This leaves

    log m >> log A,  m = O(A^(1+theta-2alpha)).

[Pollack, Theorem 1.3](https://arxiv.org/pdf/1508.05035) yields at least (log m)^2 primes p<=m^(1/4+eta) where the character is +1. At most O(log A) primes divide 2D, so at least one splitting prime survives the exceptional-prime deletion. Choose eta>0 sufficiently small. Then

    p <= A^((1+theta-2alpha)(1/4+eta)+o(1)) < A^alpha.

The strict inequality is precisely alpha>(1+theta)/6. Its root occurs in 0,...,p-1 among the endpoint indices. The endpoint strictly exceeds p and cannot be prime. This contradicts the run. The limiting exponent is (1+21/40)/6=61/240, and theta-61/240=13/48 permits the stated growing block widths. Notice the shape adapts to A; the shrinking bound on D is obtained from the *same actual prime interval*. Merely knowing each local wheel has some translate does not imply it.

## 3. Conditional uniform logarithmic ceilings

Under RH the [Dudek prime interval theorem](https://arxiv.org/abs/1402.6417) gives consecutive gaps O(sqrt(A) log A) near A. The first two blocks of size b<=log^B A then have sums O(sqrt(A) log^(B+1) A); induction keeps these finitely many primes below 2A. Hence S and D are both bounded by that amount. The full character modulus M=8|D Delta| excludes all primes dividing 2D and Delta, and satisfies

    M <= A^(2+o(1)).

For nonzero nonsquare Delta, apply [Lamzouri–Li–Soundararajan, Theorem 1.4](https://arxiv.org/pdf/1309.3595) to the index-two kernel in (Z/M)^*. Its least prime is at most (1+o(1))log^2 M. The other cases were settled by the primorial bound. This proves the 4 coefficient. Under the conjectural logarithmic-squared prime gap bound, S and D are polylogarithmic, so M<=A^(1+o(1)), giving coefficient 1. These give one-way disproof tests for GRH (or GRH plus that gap cap); they do not establish GRH or Gilbreath.

## 4. Effective exceptional count, no fixed shape

Fix C>1, B>=0, Y=(log X)^C, L=ceil(Y), and restrict to first L blocks. At most O(L log^B X) starting primes in [X,2X] have too few following primes below 3X. For block sizes b<=log^B X, the sum of all b-block spans with endpoints in [X,3X] is O(bX): each distinct physical gap appears at most b times. A block span exceeding H=X^delta can therefore occur at at most O(bX/H) positions, and each position can lie within one of the first L blocks of at most L starts for that fixed b. Summing over b costs only a power of log X. Thus outside X^(1-delta+o(1)) exceptional starts, all L block sums are <=H for the entire allowed width menu. Consequently 0<S<=H and |D|<=H. The number of relevant coefficient pairs (S,D) is O(H^2), *not* the O(H^3) physical gap-shape count.

For each pair with D!=0, use the primes in (Y/2,Y] outside 2D. There are J~Y/(2log Y) uniformly since at most O(log X/log Y) primes of this size divide D. For every valid start, all J symbols (Delta(A)/p) equal -1. Delta(A) is affine in A with invertible leading coefficient at every selected prime. The [high-moment calculation](fermat-gilbreath-affine-prime-endpoints-splitting-clock.md#2-effective-unconditional-almost-all-start-block-bound) thus applies uniformly: pairings of 2m primes contribute X(2m/J)^m; the unpaired terms are shifted primitive quadratic characters on progressions after inclusion-exclusion, bounded by O(2^m Y^m log(2Y^(2m))) after dividing by J^(2m). With m=floor(log X/((2C-1)log log X)) this is X^(rho+o(1)), rho=C/(2C-1). Zero drift cannot survive all p<=Y because their primorial exceeds H.

Taking the union over pairs gives

    #starts <= X^(1-delta+o(1)) + X^(2delta+rho+o(1)).

Balance delta=(1-rho)/3, yielding exponent (2+rho)/3=(5C-2)/(6C-3). Actual consecutivity is crucial again for controlling the large-block exception; a general polynomial tuple of primes could omit arbitrarily many intermediate primes.

## 5. Independent finite census of the enlarged class

All 664,579 primes <=10^7, block widths 1..32, endpoints within that range. Nonzero D only. For each width we maximize K over *all* starts, not merely over the marked affine eight-gap masks.

|b|maximum K|number of maxima|earliest A|S|D|last endpoint|
|---:|---:|---:|---:|---:|---:|---:|
|1|7|4|128981|2|2|129037|
|2|7|2|5536499|14|2|5536639|
|3|6|2|483991|46|-4|484207|
|4|6|2|1399399|40|-2|1399609|
|5|6|1|3170053|84|-8|3170437|
|6|6|2|12497|44|4|12821|
|7|5|8|2677|34|8|2927|
|8|5|7|235889|108|2|236449|
|9|5|5|175649|104|-4|176129|
|10|5|2|17393|90|6|17903|
|11|5|4|52889|110|4|53479|
|12|5|3|23629|124|-8|24169|
|13|5|1|1316347|186|-2|1317257|
|14|5|4|5866891|220|-4|5867951|
|15|6|1|1482011|222|-6|1483253|
|16|5|1|2140139|224|4|2141299|
|17|5|4|162937|214|-2|163987|
|18|5|1|3648391|256|16|3649831|
|19|5|3|4316159|302|-14|4317529|
|20|5|2|507359|282|-6|508709|
|21|5|3|2603743|328|-8|2605303|
|22|4|93|349|130|10|929|
|23|5|3|2607481|342|4|2609231|
|24|4|77|3469|190|4|4253|
|25|5|1|878113|340|-10|879713|
|26|5|3|328277|344|-4|329957|
|27|4|75|3701|222|8|4637|
|28|5|1|1709251|382|2|1711181|
|29|5|1|662003|398|-2|663973|
|30|5|1|9048803|480|20|9051403|
|31|5|2|4886269|520|-22|4888649|
|32|4|52|251|192|12|1091|

Seven blocks occur at width 1 and 2. At width 8 the maximum is five blocks, but this is the much larger class of arbitrary internal gaps with only block totals constrained. The peer nine-gap witnesses in the original depth-six affine family measure a different restriction. The table is not an asymptotic estimate.

```js
const X=10000000,C=new Uint8Array(X+1),P=[];
for(let p=2;p<=X;p++)if(!C[p]){P.push(p);if(p*p<=X)for(let t=p*p;t<=X;t+=p)C[t]=1;}
const out=[];
for(let b=1;b<=32;b++){let best=0,ways=0,witness=null;for(let r=0;r<b;r++){let prev=NaN,len=0,start=0;for(let i=r;i+2*b<P.length;i+=b){const d=P[i+2*b]-2*P[i+b]+P[i];if(d!==0&&d===prev)len++;else{len=d===0?0:1;start=i;}prev=d;if(!len)continue;let K=len+1;if(K>best){best=K;ways=1;witness={A:P[start],S:P[start+b]-P[start],D:d,end:P[start+K*b]};}else if(K===best){ways++;if(P[start]<witness.A)witness={A:P[start],S:P[start+b]-P[start],D:d,end:P[start+K*b]};}}}out.push({b,best,ways,witness});}
if(P.length!==664579 || String(out.map(x=>x.best))!=="7,7,6,6,6,6,5,5,5,5,5,5,5,5,6,5,5,5,5,5,5,4,5,4,5,5,4,5,5,5,5,4")throw Error("census");
console.log(out);
```

## 6. Archive lenses and missing bridge

- [Aliquot versus Collatz carries](https://github.com/eliottcassidy2000/math/commit/5319ac5ed3710bfb441067ef97d1f295195e56ee): an exact carry formula distinguishes a growing valuation from one constrained by a common driver. Here the actual interval constrains the common drift rather than letting each position pick a height.
- [Toothpick and Helmholtz energy](https://github.com/eliottcassidy2000/math/commit/b73a42117779e0694ac493c858af7a0ae890714b): prior work separates exact gradient energy from a proposed local pairing automaton. Here the integrated arithmetic progression sum is a real height budget, not a conjectural recursion on local states.
- [Riemann-sphere Collatz transfer](https://github.com/eliottcassidy2000/math/commit/75688201c54f72d7da4aa352f4cbaa100a823fca): rational approximants have a specified polar return, not every nearby analytic return. Similarly the endpoint discriminant must split at a named finite prime of the very same start and drift.

This turns the prior fixed-shape result into a genuinely adaptive bound by coupling consecutivity and splitting, not by reading a denser wheel. The missing step remains forcing a long quadratic subsequence or some comparable arithmetic structure out of every hypothetical first Gilbreath wall failure.
