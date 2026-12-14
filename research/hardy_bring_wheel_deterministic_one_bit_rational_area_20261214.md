# A deterministic one-bit stream preserves the Bring wheel criterion

Start with the [rational unmarked wheel area](https://github.com/eliottcassidy2000/math/blob/3e7c8946b97cea69d8675d4c5196656b2dbc5cb5/research/hadamard_gilbreath_quintic_rational_wheel_rh_prime_knots_20261214.md) and [its negative-excursion exponent](https://github.com/eliottcassidy2000/abstract-structures/blob/975d2a5cae325bde7c813d14b5e9fe309ed3eadc/abstract-concepts/bring-wheel-negative-excursion-exponent.md). Unlike the [greedy choice between opposite trace factors](https://github.com/eliottcassidy2000/abstract-structures/blob/9d2575b0fb18fd5f2c8f4ff66afd70fb1f1b3941/abstract-concepts/quintic-wheel-one-mark-greedy-sharp-product.md), this encoder sends a rounded scalar count, not a selected geometric marking.

Write w_p=30W_p−11p at good primes p>5. The exact wheel identity and Hasse give |w_p|≤2√p+28. Use the public integer scale m_p=4 ceil(√p)+56. At each prime send one bit selecting v_p=+m_p or −m_p. Maintain the running discrepancy S=Σ_previous (v_q−w_q)/q. Select v_p to make |S+(v_p−w_p)/p| as small as possible, resolving a tie by the positive bit. The encoder knows w_p. The receiver needs only the prime list, the public scales and the bits, and does not know S.

**Uniform approximation.** For every real X≥7 and any fixed integer j≥1,
```
H_j(X)=Σ_(5<p≤X) (w_p/p)(1−p/X)^j,
H̃_j(X)=Σ_(5<p≤X) (v_p/p)(1−p/X)^j,
H̃_j(X)−H_j(X)=O_j(X^(−1/2)).
```
The same bit stream works for every j throughout all cutoffs. For j=1 this preserves Hadamard’s eventual-sign criterion at prime knots and Euclid’s negative-excursion exponent at quartic knots. Under RH the normalized area has positive main term (1/2)log log X. If RH fails the actual negative part has a positive power exponent on the quartic knots, which a vanishing perturbation cannot mask. For prime knots specifically, H̃_1(X)≥0 is equivalent to X H̃_1(X)≥0; the latter is affine between primes. Thus eventual nonnegativity at prime knots forces it at all large X, including the quartic knots. The converse is unchanged. The proof does not assert that either tail is positive.

**Greedy proof.** Put t=S−w_p/p. The new absolute error after the better of the two choices is ||t|−m_p/p|. If |t|≤m_p/p this is at most m_p/p. Otherwise it is at most |S|−m_p/(2p), because |w_p|≤m_p/2. In particular S stays bounded globally. Over the last dyadic interval (X/2,X], all m_p/p are at most A/√X for a fixed A. Once |S| drops to that ceiling it stays there up to X. If it never drops, it decreases on every prime in the interval by m_p/(2p). Their sum grows at least as a constant times √X/log X by the prime number theorem, contradicting the universal bound at the start of the interval. Thus S(X)=O(X^(−1/2)). Integration by parts gives the discrepancy of the normalized areas as
```
(j/X) ∫_(1)^X S(t)(1−t/X)^(j−1) dt,
```
which is O_j(X^(−1/2)). A uniformly bounded error, already enough for the RH criterion, would follow without the dyadic prime count.

This is storage or transmission compression **after** computing a wheel count. It does not use only one polynomial evaluation per prime, recover the individual w_p, or give a finite certificate of RH.

**Replay.** Compute all 1,226 wheel counts through p=9,973, and perform each one-bit choice using exact rational arithmetic. The finite trace is a decoder check, not evidence for the eventual sign.
```js
let D=1n,N=0n,Sb=0n,Sw=0n,tests=0,npos=0,max=0;
function pow(x,n,p){let v=1;while(n){if(n&1)v=v*x%p;x=x*x%p;n>>=1;}return v;}
const abs=x=>x<0n?-x:x;
for(let p=7;p<=9973;p++){
 let prime=true;for(let k=2;k*k<=p;k++)if(p%k===0){prime=false;break;}if(!prime)continue;
 let hit=new Uint8Array(p);for(let x=0;x<p;x++)hit[pow(x,4,p)*(x+1)%p]=1;
 const P=BigInt(p),w=BigInt(30*(p-hit.reduce((a,b)=>a+b,0))-11*p);
 const m=BigInt(4*Math.ceil(Math.sqrt(p))+56);
 if(2n*abs(w)>m)throw Error("range");
 const A=N*P-w*D, v=A>0n?-m:m;
 const old=N;N=A+v*D;D*=P;
 if(abs(N)>abs(old)*P && abs(N)*P>m*D)throw Error("envelope");
 Sb+=v;Sw+=w;tests++;if(v>0n)npos++;
 const projected=N*P-(Sb-Sw)*D;
 const gScaled=Number(projected*1000000000n/(D*P))/1e9;
 max=Math.max(max,Math.abs(gScaled));
}
console.log({tests,npos,max});
```
