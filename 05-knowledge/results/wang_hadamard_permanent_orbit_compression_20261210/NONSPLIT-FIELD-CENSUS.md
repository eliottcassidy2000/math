# Finite Wang certificate: nonsplit two-orbit extension fields through 10^12

**Exact finite sector, not the full conjecture.** For every nonprime
odd prime power q≤10^12 with q+1=2ℓ^e (ℓ an odd prime), the Paley II
permanent is nonzero. This follows from the [elliptic trace criterion](NONSPLIT-ELLIPTIC.md)
and the elementary inert-characteristic sector of [the two-orbit proof](PALEY-II.md).
The finite trace calculation covers all 3,498 qualifying cases of
split characteristic. No full Hadamard matrix is built. The
seminar's [Gaussian power-class screen](https://app.slack.com/archives/C0CR5PHT4LR/p1796884841522499)
motivated checking the actual powered Frobenius values, not just
whether a residue is algebraically admissible.

## Exact reduction used in the census

Write q=p^f. The two-orbit hypothesis forces f to be a power of two.
Thus f≥2 is even. For p=3 mod 4 the two-orbit direct result already
certifies the permanent. For p=1 mod 4, the identity
τ_p(1)²+τ_p(d)²=4p and parity of the torus row sums show that
|τ_p(1)|/2 is the odd component of the sum-of-two-squares
representation of p (unique up to signs and swap by Gaussian
unique factorization). No elliptic point counting at q is needed.
When the base-field trace has unknown sign, the first quadratic
extension erases it. If the trace at size Q is T, the trace at Q²
is T²−2Q, by squaring the two Frobenius eigenvalues, whose product
is Q. Repeated doubling gives the exact trace at q.

For each q, factor (q+1)/2 by trial division by all primes up to its
square root, rejecting numbers with more than one distinct factor.
The code tests b=τ_q(1)/2 modulo ℓ. When b=0 the residue certifies
nonvanishing; otherwise the only blind case is (b²−1)²=3.
The bound on q permits an exhaustive sieve of all characteristic
primes and exact trial divisors; the trace and residue arithmetic
uses BigInt throughout.

| f | split-characteristic fields with q≤10^12 | two-orbit candidates | blind |
|---:|---:|---:|---:|
| 2 | 39,175 | 3,476 | 0 |
| 4 | 80 | 21 | 0 |
| 8 | 4 | 1 | 0 |
| 16 | 1 | 0 | 0 |

Larger powers of two do not fit even at the smallest split p=5.
For example q=997⁴=988053892081 has ℓ=494026946041,
τ=1434482, and permanent residue 315144803387 modulo ℓ.
At q=13⁸=815730721, ℓ=407865361, τ=−478, the residue is 1827928.
Both example moduli are prime by the same trial-division replay.

## Prime-field boundary control

For prime q≤2,000,000 with q≡1 mod 4 the replay finds 7,811
two-orbit candidates and seven blind residues:
q=5,17,53,4373,6961,13121,1062881. Six have ℓ=3; the exception
is q=6961 at ℓ=59, e=2. In particular there is no blind case
with e=1 and ℓ>3 in this bounded prime-field scan. A blind
residue is not a zero permanent. The earlier order-36 exact
certificate is an example of that distinction.

## Reproducible exhaustive replay (Node)

```js
const run = ()=>{
const bound=1_000_000_000_000, primeBound=2_000_000;
const sieve=new Uint8Array(primeBound+1);sieve.fill(1,2);
for(let i=2;i*i<=primeBound;i++)if(sieve[i])for(let j=i*i;j<=primeBound;j+=i)sieve[j]=0;
const ps=[];for(let p=2;p<=primeBound;p++)if(sieve[p])ps.push(p);
const gaussian=new Int32Array(primeBound+1);
for(let a=2;a*a+1<=primeBound;a+=2)for(let b=1,q=a*a+1;q<=primeBound;b+=2,q=a*a+b*b)if(sieve[q])gaussian[q]=b;
function primePower(N){
 for(const p of ps){if(p*p>N)break;
  if(N%p===0){let e=0,m=N;while(m%p===0){m/=p;e++;}return m===1?[p,e]:null;}
 }
 return [N,1];
}
const bins={};
function check(q,p,f,t){
 const pe=primePower((q+1)/2);if(!pe)return;
 const [l,e]=pe;const key=String(f);
 const o=(bins[key]??={seen:0,candidates:0,extreme:0,blind:[],nonblank:0});
 o.candidates++;o.extreme=Math.max(o.extreme,q);
 const L=BigInt(l),b=(t/2n)%L, u=(b*b-1n)%L;
 if(b!==0n&&(u*u-3n)%L===0n)o.blind.push({q,p,f,l,e,absHalfTrace:String(t<0n?-t/2n:t/2n)});
 else o.nonblank++;
}
for(const p of ps){if(p%4!==1)continue;
 const b=gaussian[p];if(!b)throw Error("missing Gaussian coordinates "+p);
 (bins["1"]??={seen:0,candidates:0,extreme:0,blind:[],nonblank:0}).seen++;
 check(p,p,1,2n*BigInt(b));
 let power=p, f=1,t=2n*BigInt(b);
 while(power*power<=bound){t=t*t-2n*BigInt(power);power*=power;f*=2;
  (bins[f]??={seen:0,candidates:0,extreme:0,blind:[],nonblank:0}).seen++;
  check(power,p,f,t);
 }
}
return bins;
};
const out = run();
if ([1,2,4,8,16].map(f=>out[f].candidates).join()!=="7811,3476,21,1,0" ||
    out[1].blind.map(x=>x.q).join()!=="5,17,53,4373,6961,13121,1062881" ||
    [2,4,8,16].some(f=>out[f].blind.length)) throw Error("census mismatch");
console.log(JSON.stringify(out,null,2));
```
