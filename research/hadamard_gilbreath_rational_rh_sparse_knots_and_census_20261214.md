# Sparse cutoffs and an exact rational quintic wheel census

Read the [rational prime-area RH criterion](https://github.com/eliottcassidy2000/math/blob/3e7c8946b97cea69d8675d4c5196656b2dbc5cb5/research/hadamard_gilbreath_quintic_rational_wheel_rh_prime_knots_20261214.md) and [the separate logarithmic quartic sampling result](https://github.com/eliottcassidy2000/math/commit/58b3595dfd2ad403364e3ae5f1563e92d5482b96).

**The rational area can also be sampled sparsely.** Let G(X)=sum_{5<p<=X} w_p (X-p)/p, w_p=30W_p-11p. Take any increasing knots u_j tending to infinity with gap h_j=u_(j+1)-u_j <= u_j^(3/4+o(1)); in particular n^4. Then RH for 50.a3 is equivalent to eventual G(u_j)>=0. For u<X<v consecutive sample points, the linear interpolant error comes only from summands with hinge p in (u,v). Each hinge contributes in absolute value at most h/4 times |w_p|/p. Hasse gives |w_p|/p=O(1/sqrt(u)), and there are at most h+1 primes in the interval. Thus G(X)/X differs from the normalized chord by O((h+1)^2/u^(3/2))=u^o(1). For the converse, if there were a zero of real part 1+beta with beta>0, choose 0<epsilon<beta. Adding a fixed positive multiple of X^epsilon to G(X)/X makes it eventually nonnegative if the sampled signs pass. Its Mellin pole is at epsilon, so it cannot hide the singularity from that zero. Landau at the convergence abscissa still forces a real logarithmic singularity with negative divergence, a contradiction. Under RH the all-real asymptotic already gives the sampled signs. The 3/4 exponent in the generic Hasse-only interpolation bound corresponds to an extremal full interval of like-signed hinge jumps; no claim of sharpness on actual prime coefficients is made.

**Exact finite census.** Evaluate x^4(x+1) by reduction at each modular multiplication, count missed residues directly, and use BigInt for the rational area sign. Across all 5,130 prime cutoffs with 7<=X<=50,000, there are six negative signs, one zero (at 7), and the last negative is at 47. All later sampled knots in this range are strictly positive. This provides no certificate beyond the scanned range. The floating output is only diagnostic; the sign is computed from the exact running numerator and denominator.

```js
function run(N){
const sieve=new Uint8Array(N+1);
for(let i=2;i*i<=N;i++)if(!sieve[i])for(let j=i*i;j<=N;j+=i)sieve[j]=1;
const marks=new Uint16Array(N+1);
let Q=1n,A=0n,B=0n,pc=0,neg=0,zero=0,lastNeg=0,lastZero=0,firstPos=0,final=0,low=Infinity,at=0,fA=0;
for(let p=7;p<=N;p+=2)if(!sieve[p]){
pc++;
let hits=0;
for(let x=0;x<p;x++){
const y=(x*x)%p,z=(y*y)%p,F=(z*(x+1))%p;
if(marks[F]!==pc){marks[F]=pc;hits++;}
}
const w=19*p-30*hits, sign=BigInt(p)*A-B*Q;
if(sign<0n){neg++;lastNeg=p;}
else if(sign===0n){zero++;lastZero=p;}
else if(!firstPos)firstPos=p;
final=fA-Number(B)/p;
if(final<low){low=final;at=p;}
A=A*BigInt(p)+BigInt(w)*Q;Q*=BigInt(p);B+=BigInt(w); fA+=w/p;
}
return {N,pc,neg,zero,lastNeg,lastZero,firstPos,final,low,at};
}
console.log(run(50000))
```
