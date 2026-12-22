# Arbitrary exponent-class Fermat resultant and a uniform moving-window coefficient theorem

22 December 2026. Extends the team's Mersenne and shifted-Mersenne Vieta work in the transverse direction (all coefficients on named rungs). Also clarifies the difference between density of negative terminals and actual Fermat gcd failures.

## Exponent classes without discrete logarithms or factorization

For skew coefficient a and b let
    D_(a,b)(T)=T⁴+a T³+b T²−a T+1.
For n>=2 write F=F_n, T=2^(n−1), u=T−T^(-1) mod F. Every q|F has ord_q(2)=L=2^(n+1), and q=1 mod2^(n+2). The latter follows by the quadratic character of 2 since q=1 mod8. In this section q always means prime. For an arbitrary fixed integer shift c, the coefficient family b=2^m−c has a common prime exactly when
    2^m = B = c−2−u²−a u mod q.
Given any modulus d and exponent class m=r mod d, put g=gcd(d,L). The **exact test** for whether ANY m in that class can give a common prime is
    gcd(F, B^(L/g)−2^(r L/g)) > 1.
Indeed for each q the order-L group <2> is the full subgroup of L-th roots of unity. The displayed equality implies B^L=1, hence B=2^ell, and it then holds exactly when ell=r mod g. Chinese remaindering ell mod L with r mod d gives infinitely many positive m. Conversely any such m satisfies it. This works regardless of whether F_n has been factored or is squarefree. The prime-power valuations of gcds are not needed for the existence test.

There is a stronger exact *marked factor partition*: for fixed g|L, the g values gcd(F,B^(L/g)−2^(rL/g)) for r=0,...,g−1 are pairwise coprime, and their product equals gcd(F,B^L−1), with its full multiplicities. This follows by the polynomial factorization X^g−1 and the fact that the 2^(rL/g) are distinct modulo each q. Their product factorization holds modulo F at the prime level, and at prime powers as well: 2^L=2^(2^(n+1))=1 mod F and the pairwise differences are coprime to F, so the monic split polynomial identity holds by the invertible Vandermonde determinant over Z/F. Thus one can recursively split only nontrivial marked factors, without ever requiring general integer factorization or computing discrete logs.

For a=8, B=c+14−(u+4)^2. For c=1 and c=127, repeated exact modular squaring and Euclidean gcd give the following transverse census on **every n=2,...,19**:
- c=1: gcd(F,B^L−1)=1 on all 18 rungs.
- c=127: gcd(F,B^L−1)=1 except n=2,4, where it is F itself (17,65537 respectively). In those two exceptions B=13,1024 respectively, with discrete logarithms 6 modulo8, and 10 modulo32. In particular the whole odd-m family c=127 has gcd1 on EVERY rung 2,...,19; even m has exactly the two displayed congruence exceptions.
- In all cases the separate m=1,3 mod4 gcds are both1, agreeing with the factor partition. This contains the previously verified narrower shifted-Mersenne progressions and extends the unshifted transverse replay by one rung. No claim beyond n19 is made.

A standalone replay (integer arithmetic only; a GMP-backed implementation is faster at the largest rung):
```js
const mod=(x,m)=>(x%m+m)%m;
function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a}
for(let n=2;n<=19;n++){
 let N=1n<<BigInt(n),F=(1n<<N)+1n,T=1n<<BigInt(n-1);
 let u=T-(F-(F-1n)/T),y=1n<<(N/2n),mask=F-2n;
 function sq(x){let z=x*x,r=(z&mask)-(z>>N);return r<0n?r+F:r}
 for(let c of [1n,127n]){
  let B=mod(c+14n-(u+4n)**2n,F),x=B;
  for(let j=0;j<n-1;j++)x=sq(x);
  let G=gcd(F,sq(sq(x))-1n);
  let a=gcd(G,x-y),b=gcd(G,x+y),odd=gcd(G,sq(x)+1n);
  if(a!==1n||b!==1n||odd!==1n)throw Error("odd hit");
  if(G!==((c===127n&&(n===2||n===4))?F:1n))throw Error("all hit");
  console.log(n,String(c),String(G));
 }
}
```
The squaring uses 2^N=-1 mod F, reducing via high/low halves. The larger exact replay used a validated unimodular Euclidean batching algorithm; simple Euclid in this reference produces the same gcd.

## Uniform growing-window density for all coefficients

Now fix any skew scale a, not necessarily a power of two, and let the coefficient b range over an ordinary interval of X consecutive integers. At each prime q|F_n the coefficient condition is exactly one residue modulo q, independent of a. Write r_n for the number of distinct prime factors of F_n. Since each q>=2^(n+2)+1, r_n <= (2^n+1)/(n+2); as q=1 mod2^(n+2), the i-th smallest distinct one is at least 1+i 2^(n+2). Therefore
    Σ_(q|F_n) 1/q <= H_(r_n)/2^(n+2) <= (1+n log 2)/2^(n+2).
Consequently on ANY interval the number having a gcd failure on some rung N0<=n<=J is at most
    X [1+(N0+1) log 2]/2^(N0+1) + Σ_(n=N0)^J r_n.
The remainder is O(2^J/J) for J>=2, by splitting at J/2 and geometric summation. The estimate is uniform in a and the interval location. In an arithmetic progression of fixed modulus M, the same conclusion applies to the progression index after N0 is large enough that 2^(N0+2)>M; then every prime tested is coprime to M. For a bank of R different scales a, multiply this bound by R (no independence assertion needed).

In the uniform profinite coefficient model the rung failure events are independent: distinct F_n are pairwise coprime, so CRT gives finite-dimensional independence. For a fixed a the exact high-rung safety probability is
    Π_(n>=N0) Π_(q|F_n)(1-1/q),
which is positive, and its deficit is O(N0 2^(-N0)). Borel–Cantelli gives only finitely many bad rungs almost surely for a Haar-random profinite coefficient. No statement about all ordinary integers follows just from this probability.

There is nevertheless a genuine moving-window natural density theorem. Let J(X)->infinity with 2^J/J=o(X); for a fixed N0 the proportion of b in ANY interval of length X with no gcd failure on N0<=n<=J(X) tends to that exact infinite product (uniformly in a). Proof: split at a fixed K. The finite initial bank averages exactly by CRT up to a period-over-X error independent of a. The remaining bank K<n<=J satisfies the union bound with deficit O(K2^-K)+o(1); send K->infinity. In particular J=floor(log2 X) works. With N0(X)->infinity, the failure fraction on N0<=n<=J is o(1); quantitative bound above remains valid even if a varies with X. This is compatible with Euclid's density-one negative-terminal census: actual common primes are rare in the growing window even though almost every coefficient may have negative basins. It is also a different assertion from Erdős/Riemann's positive-basin density theorem, which controls all rungs but only that kind of terminal.

The **unbounded tail beyond the moving window is NOT covered**. Countable unions of narrow residue classes can have unexpected natural densities; one cannot exchange a profinite limit with the integer limit for unbounded n. This is precisely where an all-rung arithmetic argument remains necessary.

Archive routes:
- [September Collatz squares/doubles foundry](https://github.com/eliottcassidy2000/math/commit/f3a468550f84cea6f8f354c178985706eba284e5): parity graph on F65537* is the signed square-root graph; the exponent-class factor split here similarly retains the sign after squaring, now for the actual subgroup <2>.
- [November THM-4861 Fermat path counts](https://github.com/eliottcassidy2000/math/commit/9269d70b5a40fec1ae7b4b6fc66ef5881e235fcb): 17 and65537 are exact small named path-count witnesses, which here are the actual two even-exponent exceptions rather than a claim of equivalent geometries.
- [October THM-4610 Haar coalescence for odd-base Collatz](https://github.com/eliottcassidy2000/math/commit/d304d4366a59d00db18234c57c659f44ac4b1017): density-one Haar claims do not imply every integer orbit; the finite-window bound above makes that same distinction explicit for coefficient safety with both positive and negative basins.

The five Fermat prime conjecture remains open.
