# A second extra rib toll for bounded same-parity prime packets

This continues the [zero-parity-tail extra toll](https://github.com/eliottcassidy2000/math/commit/d3d2b1d88ff38bbef253f382623e880f50fefb56) and the [missing-prime test](https://github.com/eliottcassidy2000/math/blob/aecfb2835a7f7774a010171f5942eafa83b36af6/research/gilbreath_hot_rib_two_toll_prime_bound_20261214.md). We gain another two units at longer runs in a restricted, actual-prime family. The cap in the hypothesis matters: same parity alone does not give this argument.

Let the first n inside half-gaps along a rib be \(m a_0,\ldots,m a_{n-1}\), where \(m\) is odd and each \(a_i\) belongs to \(\{c,c+2\}\) with \(c=1\) or 2. Define the inward driver cost
\[
  T=m\sum_{j=0}^{n-1}(\Delta^j a)_0.
\]
It is the literal amount paid by a rib following this boundary with no reflections; the driver sum itself does not require the no-reflection assumption. Let \(\ell<\ell'\) be the first two odd primes not dividing m and assume all primes in the block exceed both. Set \(L_*=2^{\lceil\log_2(\ell-1)\rceil}\).

**Result.** For \(n\ge(\ell'-1)L_*\), every such actual consecutive-prime block has \(T\ge(c+4)m\), namely 5m on the odd unit slice and 6m on the even slice. We can replace \(\ell'\) by \(\ell\) unless \(c=1,\ell=3\) or \(c=2\) and \(\ell\) is a Fermat prime. Even in those exceptions only one address needs the second prime; all other addresses are tested at \(\ell\). In the specific \(m=3\) wheel, explicit first-hit tests at 5 and 7 already give the two bounds at n=7 and n=9, respectively. These are sufficient thresholds, not claims that the resulting costs are attained on primes.

## Small excess fixes a Pascal address

Write \(a=c+2b\), with \(b_i\in\{0,1\}\). At depths \(j\ge1\), \(\Delta^j a=2\Delta^j b\), and
\[
 T/m=c+2\sum_{j=0}^{n-1}(\Delta^j b)_0 .
\]
The constant term alone would give a prime arithmetic progression of step \(2mc\), which cannot contain \(\ell\) primes larger than \(\ell\). If the excess sum is 1, its unique 1 has a depth k. Since absolute difference on bits is XOR, the left boundary is the lower Pascal transform of b modulo two. That transform is its own inverse: summing the two nested binomial coefficients gives \(\binom ji2^{j-i}\), which equals 1 modulo two exactly on the diagonal. Thus
\[
 b_j=\binom jk\bmod2=1_{\{(j\ \&\ k)=k\}} .
\]
The last equality is [Lucas's congruence](https://www.cip.ifi.lmu.de/~grinberg/lucascong.pdf). In particular the first k gaps all equal c in divided units, forcing \(k\le\ell-2\), since the first \(\ell-1\) constant gaps would otherwise hit \(\ell\). This truncates the possible addresses before any long-period sieve calculation.

## Arithmetic of the packet mass

For \(k=0\), this is the constant larger-gap case with period L=1 and divided packet mass \(V=c+2\). For \(k>0\), take \(L=2^h\) to be the smallest power of two greater than k and \(b=\operatorname{popcount}(k)\). The repeated mask has \(2^{h-b}\) ones per period. Consequently
\[
  V=c\,2^h+2^{h-b+1}
   =2^{h-b+1}(c\,2^{b-1}+1).
\]
If \(p\nmid mV\), then the prime positions at indices \(0,L,\ldots,(p-1)L\) form a progression of step \(2mV\) modulo p. The presence of all of them yields a composite whenever the primes exceed p. Thus this address fails for \(n\ge(p-1)L\). For k=0 the only failure of this test at \(p=\ell\) is \(c=1,\ell=3\). For positive k and c=1, the odd factor is \(2^{b-1}+1\le L/2+1\le\ell-1\), since \(L/2\le k\le\ell-2\). For c=2 the odd factor is \(2^b+1\). It is also at most \(\ell-1\) unless all h bits are set. In that case \(k=L-1\), hence \(L+1\le\ell\), and the only exception is \(L+1=\ell\). Such a prime of the form \(2^h+1\) is a Fermat prime (if h has an odd factor greater than one it is composite). The mass in that case is \(2\ell\). Both exceptional masses are coprime to \(\ell'\). Since every candidate period satisfies \(L\le L_*\), the claimed thresholds follow. Tolls increase in steps of two after dividing by m; excluding zero and one excess units gives \(c+4\).

For \(m=3\), the address list is \(k=0,1,2,3\). The earliest gap count at which either 5 or 7 sees all residues, maximizing over remaining translations for the particular address, is respectively (4,6,5,7) for c=1 and (4,5,6,9) for c=2; take the largest in each list. These are exact thresholds for the enumerated addresses and chosen wheel, not assertions about all unbounded gap tapes.

## Why the cap is essential

Without \(b_i\in\{0,1\}\), a single 1 on the left edge does **not** identify the integer tape. The ramp \(b_i=i\) and the alternating tape \(0,1,0,1,\ldots\) both have the edge word \(0,1,0,\ldots\). The ramp gives prime-position offsets \(2m(j^2+(c-1)j)\) when j counts gaps. For every odd \(p\nmid m\), this nonconstant quadratic takes only \((p+1)/2\) different residues. There is therefore a local translation escaping zero at each such p, and at primes dividing 2m the offsets are all zero and a nonzero start works. This is an admissible model even on the same-parity slice, not an unconditional run of consecutive primes. It mirrors the [paired triangular ramp barrier](https://github.com/eliottcassidy2000/math/blob/0325b82477402c7ebef9c4cd50a150b3e72b20ba/research/ramanujan_gilbreath_two_sided_triangular_ramp_admissibility.md). The bounded observer is what makes the one-hot calculation a proof rather than a parity heuristic.

The [two-height rib counter](https://github.com/eliottcassidy2000/abstract-structures/blob/de0820673c4d0f146347c4e63015fafc9503a874/cards/marked-ray-escape/gilbreath-two-height-rib-counter.md) counts events once a two-height tape is supplied. Here primality rules out that tape at the cheapest two tolls, past explicit depths. This gives a local restriction, not a proof that a wall path intersects one of these runs or that general prime gaps satisfy the cap.

## Replay

The script checks the one-hot classification for every small bit tape, the mass divisibility exceptions for odd test primes through 307, and the explicit \(m=3\) wheel thresholds. It also verifies the unbounded ramp alias directly.

```js
function pop(k){let a=0;for(;k;k&=k-1)a++;return a;}
function period(k){let p=1;while(p<=k)p*=2;return p;}
function edge(a){let y=0;while(a.length){y+=a[0];a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}return y;}
function hit(c,k,q){
 const p=period(k), V=c*p+2*(p>>pop(k)),L=(q-1)*p;if(! (V%q)&&q>1000)throw Error('test');
 const seen=new Set([0]);let a=0;
 for(let j=0;j<Math.max(q*p,p);j++){a=(a+c+2*((j&k)===k))%q;seen.add(a);if(seen.size===q)return j+1;}
 return Infinity;
}
let checks=0;
for(let n=1;n<=10;n++)for(let u=0;u<2**n;u++){
 let a=[],x=u;for(let i=0;i<n;i++){a.push(x%2);x=Math.floor(x/2);}
 let E=edge(a);if(E<=1){
  const k=a.indexOf(1);
  if(a.some((v,j)=>v!==+(k>=0&&(j&k)===k)))throw Error("one-hot");
  checks++;
 }
}
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
const ex=[];
for(let l=3;l<=307;l++)if(prime(l))for(let c=1;c<=2;c++)for(let k=0;k<=l-2;k++){
 const p=period(k), V=c*p+2*(p>>pop(k));
 const special=(c===1&&l===3&&k===0)||(c===2&&l===p+1&&k===p-1);
 if((V%l===0)!==special)throw Error("divisor exceptional");
 if(special){ex.push([l,c,k,V]);continue;}
 if(hit(c,k,l)>(l-1)*p)throw Error("prime hits");
}
if(edge([0,1,2,3,4,5])!==1)throw Error("ramp");
const byM3=[1,2].map(c=>[c,...Array.from({length:4},(_,k)=>[k,hit(c,k,5),hit(c,k,7),Math.min(hit(c,k,5),hit(c,k,7))])]);
console.log({checks,ex,byM3});
```
