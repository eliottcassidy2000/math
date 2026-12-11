# Monotone radix repair has no bounded alphabet

[Hadamard's repair](https://github.com/eliottcassidy2000/math/commit/426f12950ba82b7b8065058f1d898a751175af49) gives a finite monotone column alphabet for every reduced clock. [Euclid's converse](https://app.slack.com/archives/C0CR5PHT4LR/p1796957949024889) makes the alphabet choice exact: for a radix b>=2, the one-exception law after any positive number of full radix tours holds if and only if b lies in ±<u> over the reduced modulus. The nonunit case is ruled out by an additive frequency of prime order dividing b and the modulus; the unit case follows by replacing 2 with b in the primitive-conductor logarithmic proof. Multiple tours do not help with a nonunit or nonflat Fourier value.

Set A=2^180, B=3^86, u=A/B for the literal equal-block fork. For every sufficiently large prime n, the fully reachable modulus Q_n=A^n-B^n is coprime to 6 times the translation difference Delta and the multiplier has order exactly n. On this family every repairing radix satisfies
[
 b \ge \left\lceil\frac{A^n-B^n-A^{n-1}}{B^{n-1}}\right\rceil
 =\left\lceil(A-1)(A/B)^{n-1}-B\right\rceil.
]
In particular no fixed radix works everywhere, and there is no finite menu from which one can always choose a working radix. In the worst case the cost in binary tours grows exponentially in the clock period n (base A/B > 14 trillion). The cost here is only for the monotone family, not for all possible restrictions on the original physical words.

**Proof.** The literal Delta is given in the exact replay below; gcd(A-B,Delta)=1. For any prime ell dividing Delta with ell not dividing AB, the order of A/B modulo ell is greater than 1. Any prime n bigger than all these finitely many orders makes ell impossible as a divisor of Q_n; primes dividing AB cannot divide Q_n either. Coprimality to 6 is immediate. For any n>=2, u^n=1 modulo Q_n, and if 1<=j<n then 0<A^j-B^j<Q_n, so the order is exactly n.

If a smaller b worked, it would satisfy bB^j = ±A^j modulo Q_n for some 0<=j<n. The strict bound implies bB^j+A^j<Q_n. Equalities of residues could then only come from literal equality bB^j=A^j. At j=0 this says b=1; at j>0 it violates coprimality of A and B. Impossible.

For comparison, without making an alphabet assumption, any nontrivial restriction using m binary blocks and giving exact one-exception weights at every residue requires 2^m >= Q_n-1: every bucket except possibly one needs a transcript. The trivial one-word delta measure (zero background) is excluded from this comparison. This only gives m >= (180-o(1))n, and leaves open whether a nonmonotone restriction can approach that linear scale.

~~~js
const a=2n**90n,b=3n**43n,A=a*a,B=b*b;
const c=1675860773189262568668008129n;
const d=5064803067389818908286079719491245657566277740295541179n;
const Delta=d-(a+b)*c;
const gcd=(x,y)=>y===0n?(x<0n?-x:x):gcd(y,x%y);
if(gcd(A-B,Delta)!==1n||A/B<=14000000000000n)throw Error("constants");
for(const n of [3n,5n,7n,11n,13n,17n]){
 const Q=A**n-B**n;
 if(gcd(Q,6n*Delta)!==1n)throw Error("sample not reachable");
 for(let j=1n;j<n;j++)if((A**j-B**j)%Q===0n)throw Error("period");
}
~~~
