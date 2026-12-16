# A three-site collision changes the clearance sign without curing nonreal roots

The [two-site collision test](https://github.com/eliottcassidy2000/math/blob/0afdb0780700dd8aee7721fee1bdcdb18c1a56d2/research/fermat-gilbreath-thinning-poisson-binomial-and-permanent-collision.md) ties real roots to the variance and complete-clearance comparison. That equivalence stops at three sites. Here is an explicit CRT example with negative pair correlations, variance below the matched binomial, and yet a larger initial probability of total clearance. Adding clean primes eventually reverses the clearance comparison but never restores real roots.

Protect the sole endpoint 0, and take half-offset sites {1,18,52}. Use primes 5 and 17 first; primes 7,11,13 are deliberately not used. The sites have distinct legal residues at 5 and the same legal residue at 17. The count probabilities, in order 0 through 3, are (4,0,45,15)/64: the collision clears all three with probability 1/16; otherwise the 5-draw deletes at most one. A single site survives with probability 45/64 and a named pair with probability 15/32, giving covariance −105/4096 for every pair. The matched binomial nevertheless gives just (19/64)^3 for complete clearance, less than 1/16. The polynomial cannot factor into Bernoulli terms: it has nonzero constant and leading coefficients and a zero linear coefficient.

Now append all primes from 19 upward, in increasing order. They are clean because the nonzero site and endpoint differences have no prime factor above 17. The matched binomial changes from underestimating clearance to overestimating it at **47**, and overestimates at every later cutoff. The count polynomial has a nonreal pair at **every** cutoff. This is a toy CRT system, not a claim about the full cap-83 Gilbreath row.

## Exact verification, including the unbounded tail

Use the count polynomial P(z) and normalize its factorial coefficients via G(w)=P(1+w/μ)=1+w+bw²+aw³, where μ is the mean. This affine change does not change real-rootedness. A clean rate x=(q−1)^−1 multiplies the normalized j-th coefficient by (1−jx)/(1−x)^j. For j=2,3 this is at most 1 and at least 1−4x² for q>10000 (binomial expansion). Therefore all future factors combined, for any finite cutoff, have product at least 1−4/9999 using the sum over all integers instead of primes.

The exact 10000-cutoff replay below bounds every later coefficient by 0.023840≤a≤0.023855, 0.311240≤b≤0.311380, and μ≤0.702. This box forces a negative discriminant: evaluating b²−4a−4b³−27a²+18ab in the unfavorable direction gives an upper bound below −0.00064. It also forces complete clearance below the matched binomial, since their difference is μ²[(b−1/3)+μ(1/27−a)].

```js
let P=[4n,0n,45n,15n],D=64n,flip=0
const prime=q=>{for(let d=2;d*d<=q;d++)if(q%d===0)return false;return q>=2}
for(let q=19;q<=10000;q++)if(prime(q)){
 const L=BigInt(q-1)
 P=P.map((p,i)=>(L-BigInt(i))*p+BigInt(i+1)*(P[i+1]??0n));D*=L
 const [d,c,b,a]=P, m=c+2n*b+3n*a
 const disc=b*b*c*c-4n*a*c*c*c-4n*b*b*b*d-27n*a*a*d*d+18n*a*b*c*d
 const diff=27n*d*D*D-(3n*D-m)**3n
 if(disc>=0n)throw Error("nonreal")
 if(diff<0n&&!flip)flip=q
 if((q<47)!==(diff>0n))throw Error("clearance comparison")
}
if(flip!==47)throw Error("first cutoff")
const mu=P[1]+2n*P[2]+3n*P[3], a=P[3]*D*D,b=(P[2]+3n*P[3])*D
if(1000n*mu>702n*D ||
 1000000n*a>23855n*mu**3n || 1000000n*a*9995n<23840n*mu**3n*9999n ||
 100000n*b>31138n*mu**2n || 100000n*b*9995n<31124n*mu**2n*9999n)throw Error("tail box")
const l=23840n,u=23855n,v=311240n,w=311380n,M=1000000n
if(w*w*M-4n*l*M*M-4n*v**3n-27n*l*l*M+18n*u*w*M>=0n)throw Error("box discriminant")
if((27n*w-9n*M)*1000n+702n*(M-27n*l)>=0n)throw Error("box clearance")
```

The leading coefficient remains positive, so a negative cubic discriminant indeed means one real root and a nonreal pair. The contrast with the [clean-tail factorization](https://github.com/eliottcassidy2000/math/blob/40082ee86e8239284e97dd5c2ea075c77b50abbe/research/gilbreath-clean-crt-tail-poisson-binomial-and-cost-order.md) is that real-rootedness cannot be inferred from the correct direction of a single rare-event comparison, even after indefinitely long thinning.
