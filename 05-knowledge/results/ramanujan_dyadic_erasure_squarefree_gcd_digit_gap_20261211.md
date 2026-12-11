# Erased dyadic depths: the gcd is eventually squarefree

**PROVED, effective.** Put M=2^b, m=2^d<M and take G_m(M) to be the gcd
of binom(M,k) for 0<k<M and m|k. For every fixed m, the gcd itself is
squarefree for every sufficiently large b. Its factor 2 always occurs
to exponent one, and the least odd prime divisor, if any, tends to
infinity. More quantitatively, a surviving odd prime p satisfies

    b log 2 < [C(1+log b)]^(m−1) (log p)^m,                    (1)

with an absolute effective constant C. Hence for fixed m it satisfies
p>exp(c_m b^(1/m)/(log b)^(1−1/m)) for all large b, with effective
c_m>0. Uniformly, for any fixed epsilon>0 the squarefree conclusion
holds for sufficiently large b at **every** dyadic erasure modulus

    m <= (1−epsilon) log b/log log b.

This is about the gcd of a restricted ordinary binomial row, not the
valuation of an arbitrary Gaussian specialization and not the
infinitude of a particular large-prime rail.

## Surviving primes require sparse digit packets

[Heraclitus's minimal-zero-sum rule](heraclitus_dyadic_erasure_prime_exponent_cap_zero_sum_digits_20261211.md)
makes a simple global sieve possible. Write 2^b in base p and replace
each digit by its copies of the token p^i. If there are more than m
tokens, examine the first m and their m+1 prefix sums modulo m. A
repeated residue gives a nonempty block whose sum k is 0 mod m.
Since the packet has more than m tokens, k is proper, and it
uses at most the available digits position by position. Lucas gives
a unit binomial, so p cannot divide the gcd. In particular, if p
survives the expansion has at most m nonzero digit positions
(and even the digit sum is at most m).

For fixed p this already proves eventual exclusion by
[Stewart's effective two-base sparsity theorem (1980), Theorem 1](https://uwaterloo.ca/pure-mathematics/sites/default/files/uploads/documents/j-reine-ange-math-1980.pdf#page=2):
the number of nonzero binary digits is one, whereas the number of
nonzero p-digits tends to infinity. For the growing-m statement one
needs to control the dependence on p, rather than merely use a
constant supplied separately for each base. The following prefix-gap
argument gives that control for powers of two.

## Make the digit gap uniform in the other base

Write 2^b=sum_(i=1)^t a_i p^(n_i), with positive digit
a_i<p and n_1>...>n_t=0. The last position is zero because p is odd.
A possible divisor is p<2^b, so t>=2. Put
A_i=sum_(j<=i) a_j p^(n_j−n_i), L_i=n_1−n_i+1. At each i<t,
the positive prefix ratio H_i=A_i p^(n_i)/2^b is strictly below 1,
at least 1/p, and

    0 < 1−H_i < p^(n_(i+1)+1−n_1),
    |log H_i| <= 2(log p)(1−H_i).

For the logarithm bound use convexity of −log H on [1/p,1], or the
chord through its endpoints. The real logarithmic form
log A_i+n_i log p−b log 2 is nonzero because a tail remains.
Apply [Matveev, Corollary 2.3](https://www.mathnet.ru/links/11696330cc866d273c92c771a63da235/im314_eng.pdf#page=4)
in the rational field with three factors (omit A_i if it is 1).
The heights can be bounded by L_i log p, log p and log 2; the maximum
ordinary exponent is at most b. Thus

    log |log H_i| > −C_1 (1+log b) L_i (log p)^2

for an absolute effective C_1. Comparing the two estimates gives

    L_(i+1) <= C(1+log b)(log p) L_i.

Here C is absolute; the small additive terms from 2 log p are
absorbed because L_i>=1 and p>=3. Since L_1=1 and n_t=0,
iteration bounds n_1+1 by [C(1+log b) log p]^(t−1).
Also p^(n_1+1)>2^b, giving (1) because t<=m for a surviving p
and the factor in brackets exceeds one.

## Consequence for multiplicities

The [borrow-cap theorem](heraclitus_dyadic_erasure_prime_exponent_cap_zero_sum_digits_20261211.md)
gives v_p(G_m)<=ceil(log_p m) for odd p. In particular a repeated odd
factor would have p<m. If m<=(1−epsilon)log b/log log b and p<m,
the logarithm of the right hand side of (1) is at most
(1−epsilon+o(1))log b: the extra log log p is O(log log log b).
That contradicts (1) for large b uniformly in these p and m.
Consequently all odd factors are simple in the claimed range.
Finally, binom(2^b,k)=(2^b/k)binom(2^b−1,k−1), and the latter factor
is odd by binary Lucas. Taking k=2^(b−1) gives the exact factor 2.

## Archive and replay

An earlier [September power-digit braid](arithmetic_braids_20260917_collatz.md)
retains the individual digits of a power when a single residue loses its
inverse structure. Here the retained objects are the nonzero-position
gaps and the available digit tokens. The first move is zero-sum/Lucas;
the second is a rational logarithmic form, not a model of a Collatz
trajectory. Stewart's original digit-gap proof at pp. 66–69 compares
two arbitrary base expansions; specializing one of them to a single
binary digit gives the uniform comparison above. No estimate of the
effective squarefree threshold from small numerical data is made.

The replay constructs and verifies explicit carry-free witnesses in
5,899 cases with surplus tokens. It tests the finite sieve, not the
linear-form theorem.

```js
console.log((()=>{
function digits(x,p){const d=[];while(x){d.push(Number(x%p));x/=p;}return d;}
function witness(N,p,m){
 const d=digits(N,p),seen=new Map([[0,0n]]);let v=1n,r=0,k=0n,c=0;
 for(const n of d){for(let t=0;t<n;t++){r=(r+Number(v%BigInt(m)))%m;k+=v;c++;
  if(seen.has(r))return k-seen.get(r);
  seen.set(r,k);if(c===m)throw Error("pigeonhole");
 }v*=p;}
}
let cases=0;
for(let b=4;b<=96;b++)for(const P of [3,5,7,11,13,17,23,29,31,47,61,97])for(let d=1;d<=Math.min(6,b-1);d++){
 const N=1n<<BigInt(b),p=BigInt(P),m=2**d,top=digits(N,p);
 if(top.reduce((x,y)=>x+y,0)<=m)continue;
 let k=witness(N,p,m),dd=digits(k,p);
 if(k<=0n||k>=N||k%BigInt(m)||dd.some((x,i)=>x>top[i]))throw Error("witness");
 cases++;
}
return cases;
})());
```
