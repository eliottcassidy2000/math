# Exactly two triples have prime squarefree kernel

For positive n let `sf(n(n+1)(n+2))` denote the product of primes with **odd exponent**, not merely exponent one. Then the complete list with prime kernel is

    n=8, kernel 5;
    n=9800, kernel 29.

Kernel 1 never occurs. This closes the moving **single-prime** branch of the [two-rail reduction](./littlewood-erdos935-prime-twist-two-pell-rails.md) unconditionally. It does not close the multi-prime branch or either all-start upper conjecture.

## From the triple to two Pell rails

If n is odd the three terms are pairwise coprime, so kernel 1 or a prime would leave at least two squares at distance at most 2, impossible for positive squares. If n is even the center is coprime to both endpoints and their only common prime is 2. One endpoint has 2-adic valuation exactly one. For kernel 1 or 2, the center must be square. Kernel 2 would require one square endpoint and one twice-square endpoint, giving two consecutive positive squares at the center and an endpoint. Kernel 1 would require that the endpoints both be twice squares (both squares are excluded by the endpoint of valuation one); then two positive squares differ by 1, again impossible.

For an odd prime kernel p, the center cannot carry p: both endpoints would be twice squares. Thus (n+1=y^2), and the endpoints have kernels 2 and 2p in one order or the other. This is exactly the forward and reverse Pell case from the preceding reduction.

## Use the index shift before taking the kernel

Put ((1+sqrt2)^r=A_r+P_rsqrt2), so (P_0=0,P_1=1,P_{r+2}=2P_{r+1}+P_r). All positive solutions to (y^2-2a^2=pm1) are given by these powers, with sign ((-1)^r). The step-two Cassini identity is

    P_(r−1) P_(r+1) = P_r² + (−1)^r.

Also (gcd(P_s,P_t)=P_{gcd(s,t)}), by the addition formula (P_{a+b}=A_bP_a+A_aP_b), (gcd(A_a,P_a)=1), and the Euclidean algorithm on the indices. We use the classical Pell-square classification: the only positive square terms are (P_1=1) and (P_7=169), and the only positive term twice a square is (P_2=2). See [McDaniel, *An Easy Determination of the Fibonacci and Pell Squares*](https://www.fq.math.ca/Papers1/49-2/McDaniel.pdf) for a proof and its earlier attributions.

**Forward.** Here n=2P_r² with r>0 even, and ((n+2)/2=P_r²+1=P_{r−1}P_{r+1}). The factors are coprime because the indices are odd and differ by two. If their product has kernel p, one factor must be a square. Hence either r−1 or r+1 equals 1 or 7: (r∈{2,6,8}). The factorizations are (1·5), (29·169), and (169·985), respectively, with (985=5·197). The first two give the claimed starts; the third is not a prime twist.

**Reverse.** Here (n+2=2P_r²), r odd, and (n/2=P_r²−1=P_{r−1}P_{r+1}). For n>0 we have r≥3. The two factors have gcd 2. After removing the common square 4 their halves are coprime; one must be square if the product has prime kernel. Thus one Pell number is twice a square, which forces r=3. At r=3 the product of the halves is ((P_2/2)(P_4/2)=1·6), not an odd prime twist. There is no reverse start.

The measurable improvement over the earlier effective quartic reduction is an exact list, with no large height bound and no parameter-dependent search. In particular a large fixed-fraction outlier for #935(iii) cannot have an odd-valuation kernel supported on only one prime. Several-prime kernels may still move; this does not supply the missing abc-free pointwise upper bound for #367 or #935.

The same Pell strip occurs in the [older square-offset product identity](./fermat-erdos367-935-pell-growing-prime-obstruction.md), but the shift-two product here has **coprime odd-index factors** or **coprime even-index halves**. That is what changes the moving prime into a fixed Pell-square check.

## Exact small replay

The identities below are tested for 100 indices and all remaining candidate starts. The infinite exclusion uses the Pell square classification, not the replay cutoff.

```js

const P=[0n,1n],A=[1n,1n];
for(let j=2;j<=102;j++){P.push(2n*P.at(-1)+P.at(-2));A.push(2n*A.at(-1)+A.at(-2));}
function gcd(a,b){return b?gcd(b,a%b):a}
for(let r=1;r<=100;r++){
 const s=r%2?-1n:1n;
 if(A[r]**2n-2n*P[r]**2n!==s||P[r-1]*P[r+1]!==P[r]**2n+s)
  throw Error(r);
 if(gcd(P[r-1],P[r+1])!==(r%2?2n:1n))throw Error("gcd "+r);
}
function kernel(n){let k=1;for(let p=2;p*p<=n;p++){let v=0;while(n%p===0){v++;n/=p;}if(v%2)k*=p;}return k*n;}
const rows=[2,6,8].map(r=>{let n=Number(2n*P[r]**2n);return [n,kernel(kernel(n)*kernel(n+1)*kernel(n+2))];});
if(JSON.stringify(rows)!=="[[8,5],[9800,29],[332928,985]]")throw Error(JSON.stringify(rows));
if(kernel(kernel(48)*kernel(49)*kernel(50))!==6)throw Error("reverse");

```
