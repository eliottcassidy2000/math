# Exact even-order obstruction for the Kummer sign sensor

The [odd-order sensor](https://github.com/eliottcassidy2000/math/blob/4bb8b86a47720eb2d607e9252ed669e488fc3cf5/research/hardy-gilbreath-signed-shell-odd-kummer-sign-readout.md) separates the aligned 3-exponent while hiding all other supported primes. Even orders have an exact exception, controlled by real quadratic subfields, not merely by whether an order and the support have a common factor.

Let S be a fixed prime support of size k containing 3, and M≥2. At primes P≡1 mod M outside S, look at the M-th power residue characters of S, and require every coordinate other than 3 to be trivial. For even M define R to be the set of squarefree d supported on S with D(d)|M, where D(d)=d for d≡1 mod 4, D(d)=4d otherwise, and D(1)=1. For odd M put R={1}. Set
```
g = 2 if some d in R is divisible by 3; g = 1 otherwise.
```
**The maximum attainable order of the isolated 3-coordinate is M/g.** It is attained at rational primes of density
```
|R| φ(M/g) / (M^k φ(M)).
```
In the same shell regime as the odd-order result, a bit asking for the unmatched face's residue therefore retains the leading fraction 1−g/M; the growing-order alias cutoff is measured by M/g, not M itself. The stand-alone mod-27 bit is a different read and still resolves the original finite signed difference exactly.

For even M, full order is lost precisely when 3|M and either 4|M or M is divisible by another supported prime congruent to 3 mod 4. Indeed D(3)=12. If 4 does not divide M, an eligible d containing 3 has to be odd and 1 mod 4, so it must contain a second prime congruent to 3 mod 4. Conversely the product of the two such odd primes is 1 mod 4 and its discriminant divides M.

## Why the relations are exactly quadratic

Let K=Q(ζ_M). The Kummer kernel is the set of exponent vectors a mod M for which r=∏_{p∈S}p^{a_p} is in K^{×M}. Because ζ_M is in K, this is equivalent to the positive real M-th root β of r belonging to K. Then Q(β) is an abelian Galois field over Q, and it is real. Every conjugate is a real M-th root of r, so there is only one possible conjugate for odd M and at most two for even M. Thus β is rational or quadratic; in the quadratic case its other conjugate is −β, and β² is rational. Valuations therefore force every a_p to be zero or M/2 (or just zero if M is odd). Conversely such a vector has β=√d where d is the product of the chosen primes. The [quadratic conductor theorem](https://math.stanford.edu/~conrad/248APage/handouts/quadchar.pdf) says √d∈Q(ζ_M) exactly when D(d)|M. This describes the full kernel, including when the primes dividing d ramify in K.

By the Kummer pairing, the subgroup of Frobenius exponent vectors s over K is the annihilator of that kernel in (Z/M)^k; it has size M^k/|R|. If s_p=0 for p≠3, a relation involving 3 imposes exactly that s_3 be even, and no such relation imposes anything if there is none involving 3. Hence s_3 runs through multiples of g and has maximum order M/g. In the full Galois extension over Q, conjugation on this subgroup scales by units modulo M, so the φ(M/g) maximizing s form a conjugacy-invariant subset. [Chebotarev](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf) divides its size by φ(M) M^k/|R|, proving the density. Only unramified primes count, and these elements restrict to the identity on K as required.

## Replay for S={2,3,5}

At M=6 full order works: P=1831, with 3^((P−1)/6)=1159 mod P of order 6; 2 and 5 give 1 by the same exponent. At M=12 full order is forbidden, but P=11161 realizes the sharp order 6, with 3^((P−1)/12)=3814 mod P. At M=24 the maximum is 12 and P=16729 realizes it with residue 4942.

```js
function pow(a,n,p) {
 let r=1;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)r=r*a%p;
 return r;
}
for(const [M,P,res,ord] of [[6,1831,1159,6],[12,11161,3814,6],[24,16729,4942,12]]) {
 for(let d=2;d*d<=P;d++)if(P%d===0)throw Error("not prime");
 const e=(P-1)/M;
 if(!Number.isInteger(e)||pow(2,e,P)!==1||pow(5,e,P)!==1||pow(3,e,P)!==res)throw Error("reading");
 for(let j=1;j<=ord;j++)if((pow(res,j,P)===1)!==(j===ord))throw Error("order");
}
```
This is a separation test on wheel phases, not an occurrence claim for prime runs.
