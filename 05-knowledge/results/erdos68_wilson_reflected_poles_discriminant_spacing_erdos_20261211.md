---
status: PROVED
scope: Prime-power cancellation inside Wilson-reflected pairs for Erdős 68; not irrationality
date: 2026-12-11
---

# Wilson-reflected factorial pairs: exact pole, and an average spacing bound

For [Erdős #68](https://conjectures.io/problems/erdos68-erdos-68), write
\(d_j=j!-1\). For an odd prime \(p\), take odd
\(3\le m<n=p-1-m\) with \(m! \equiv1\bmod p\).
Wilson reflection makes \(n!\equiv1\bmod p\) too.
Let \(a=v_p(d_m)\), \(b=v_p(d_n)\), and put
\[
 W_p=\frac{(p-1)!+1}{p},\qquad
 L_m=\prod_{j=1}^m(1-p/j),\qquad
 U_m=\frac{1-L_m}{p}\in\mathbb Z_{(p)}.
\]
Here \(\mathbb Z_{(p)}\) consists of rationals whose denominators are
prime to \(p\).

**Exact pair pole.** The exponent of \(p\) in the reduced denominator of
\(1/d_m+1/d_n\) is
\[
 \max\{0,\ a+b-1-v_p(U_m-W_p)\}. \tag{1}
\]
In particular, if \(H_m=\sum_{j\le m}j^{-1}\) in \(\mathbb F_p\)
differs from \(W_p\bmod p\), then \(a=b=1\) and the pair retains its
simple pole. When \(a=b=1\), complete cancellation is equivalent
to \(H_m=W_p\bmod p\). More generally every loss of the maximum pole
requires this congruence, though at higher powers it need not suffice.

The potential cancellation sites, lifted from just \(m! \equiv1\) to
the two tests
\[
                 m!\equiv1,\qquad H_m=W_p\pmod p, \tag{2}
\]
obey a spacing law not implied by Wilson reflection alone.
Let \(B_p\) consist of all \(1\le m\le p-2\) passing (2), including
extra sites that may not correspond to a reflected pair. Then:

* For every fixed \(\epsilon>0\), for all but
  \(O_\epsilon(X^{1-3\epsilon})\) primes \(p\in[X,2X]\), any two
  elements of \(B_p\) differ by more than \(X^{1/3-\epsilon}\)
  (take \(0<\epsilon<1/3\)).
* The mean of \(|B_p|\) over those primes is
  \(O(\sqrt X(\log X)^{1/4})\). In particular, for each fixed
  \(\epsilon>0\), the bound \(O_\epsilon(p^{1/2+\epsilon})\)
  holds on a density-one set of primes.
* More locally, for \(1\le Y\le X\), the mean over \(p\in[X,2X]\) of
  the **maximum** number of \(B_p\) sites in an interval of length \(Y\)
  is \(O(1+X^{-1/4}Y^{3/4}(\log X)^{1/4})\).

These are tests on internal pair cancellation, not a survival theorem
for the entire reciprocal sum. In particular three or more orbits,
unpaired indices, or the Wilson endpoint can cancel with one another.
Compare [Cook's prime-power survival criterion and Wilson discussion](https://wcook04.github.io/practical-formal-verification/papers/erdos68-factorial-reasoning-surface.pdf)
and [Weil's reduced-denominator block bound](https://github.com/eliottcassidy2000/math/commit/8000bd818575ae272162d1b306f697860ca55090).
The real-series irrationality remains open.

## Deriving the pole

Since \(m\) is odd,
\[
 n!m!=-\frac{(p-1)!}{L_m}=\frac{1-pW_p}{L_m},\qquad
 n!m!-1=\frac{p(U_m-W_p)}{L_m}.
\]
The denominator \(L_m\) is a \(p\)-adic unit, and \(U_m\bmod p=H_m\).
Now \(d_m+d_n=(n!m!-1)-d_md_n\).
If \(v_p(n!m!-1)<a+b\), then its valuation is the valuation of
this difference; otherwise \(d_m+d_n\) is divisible by \(p^{a+b}\)
and no \(p\)-pole remains. This is (1). For unequal \(a,b\), the
valuation of \(d_m+d_n\) is \(\min(a,b)\) and there can be no loss
of the maximum. For \(a=b\) a loss requires
\(v_p(n!m!-1)>a\), in particular \(U_m-W_p\equiv0\bmod p\).
The fixed point \(m=n\) is excluded: its term occurs only once.
The reflected index \(m=1\) at \(n=p-2\) is also excluded from
the pair formula because \(1!-1=0\).

## Every short repeated cancellation is a discriminant divisor

For integer \(h\ge1\), let \(P_h(T)=\prod_{i=1}^h(T+i)\),
\(F_h=P_h-1\), and \(\Delta_h=\operatorname{disc}(F_h)\).
Two sites \(m,m+h\in B_p\) give
\[
   P_h(m)=1,\qquad
   P_h'(m)/P_h(m)=H_{m+h}-H_m=0 \pmod p. \tag{3}
\]
All denominators here are units because \(m+h<p\).
Thus a starting site of a gap \(h\) is a repeated root of \(F_h\bmod p\).

**The discriminant does not vanish.** For \(h\ge5\) all roots of
\(P_h-1\) are simple real numbers between \(-h-1\) and \(0\).
Indeed at each integer root of \(P_h\) the level-one polynomial is
negative. At the midpoint \(-i-1/2\) between the \(i\)-th and
\((i+1)\)-th integer roots, the magnitude of \(P_h\) is
\(A_i A_{h-i}\), where \(A_j=\prod_{\ell=1}^j(\ell-1/2)\).
The magnitude is minimized at balanced \(i\), where for \(h=5\)
it is \(A_2A_3=45/32>1\), and it increases with \(h\).
So every positive bounded lobe gives two roots of \(P_h-1\);
the positive exterior lobes give one each inside the stated range.
Counting signs of the alternating lobes accounts for all \(h\) roots.
For \(h=1,2,3,4\) there is no critical point with value 1:
for \(h=2\) the critical value is \(-1/4\); the centered cubic
\(y^3-y\) has critical values \(\pm2/(3\sqrt3)\);
the centered quartic \(y^4-(5/2)y^2+9/16\) has critical values
\(9/16,-1\). In particular for all \(h\),
\[
        0\le\log|\Delta_h|\ll h^2\log(2h). \tag{4}
\]

If \(h<p\), the number of possible shorter-gap start sites
is at most \(\deg\gcd(F_h,F_h'\bmod p)\le v_p(\Delta_h)\).
For the latter inequality the Sylvester matrix has mod-\(p\)
nullity equal to the gcd degree (the leading terms retain degree).
Lift invertible row and column operations modulo \(p\) over the
localized integers: each zero row modulo \(p\) contributes a
factor of \(p\) to its determinant. That determinant equals
the discriminant up to sign, since \(F_h\) is monic.
Counting just bad primes would lose the distinction between one
and many gap starts.

## Average and short windows

For a gap cutoff \(1\le H<X\), summing the bounds (4) over \(h\le H\)
shows that the total number of possible starts of short gaps over
all primes in \([X,2X]\) is
\[
 \sum_{h\le H}\sum_{p\in[X,2X]}v_p(\Delta_h)
       \ll \frac{H^3\log(2H)}{\log X}. \tag{5}
\]
This gives the first assertion by setting \(H=\lfloor X^{1/3-\epsilon}\rfloor\);
it even excludes all short gaps for primes not dividing any of the
first \(H\) discriminants. For a more sensitive count, in any
interval of length \(Y\) each successive long gap costs more than \(H\)
positions; there are at most \(Y/H\) of them. Use the **global** sum of
short start candidates for that prime to bound every such interval
at once. On average this gives \(O(1+Y/H+H^3\log(2H)/X)\), by the
prime number theorem. Taking
\(H=\lfloor(XY/\log X)^{1/4}\rfloor\) gives the stated local bound.
For the full interval use \(Y=2X\) in the same inequality.
Markov gives the density-one consequence. No equidistribution of
factorials or independent harmonic-sum model enters the proof.

## Exact finite first-lift check

Modulo \(p^2\), the recurrence verifies \((d_m+d_n)/p=H_m-W_p\bmod p\)
for all strict odd reflected pairs at primes up to 20,000.
This is a check, not support for a claim of zero cancellations
beyond that window. Products in the code stay below \(20{,}000^3<2^{53}\).

~~~javascript
const N=20000;
const composite=new Uint8Array(N+1);
for(let i=2;i*i<=N;i++)if(!composite[i])for(let j=i*i;j<=N;j+=i)composite[j]=1;
let primes=0, pairs=0, unitCancels=0, harmonicHits=0, minGap=Infinity;
const examples=[];
for(let p=5;p<=N;p++)if(!composite[p]){
  primes++;
  const mod=p*p, f=new Float64Array(p), inv=new Float64Array(p), H=new Float64Array(p);
  f[0]=1;inv[1]=1;
  for(let m=1;m<p;m++){
    f[m]=(f[m-1]*m)%mod;
    if(m>1)inv[m]=(p-Math.floor(p/m)*inv[p%m]%p)%p;
    H[m]=(H[m-1]+inv[m])%p;
  }
  const W=((f[p-1]+1)/p)%p;
  let prev=0;
  for(let m=3;m*2<p-1;m+=2){
    const n=p-1-m;
    if(f[m]%p!==1)continue;
    pairs++;
    if(f[n]%p!==1)throw Error("reflection");
    const u=(f[m]-1)/p,v=(f[n]-1)/p;
    const equal=(H[m]===W);
    if((u+v+W-H[m])%p!==0)throw Error("lift");
    if(equal){
      harmonicHits++;
      if(prev)minGap=Math.min(minGap,m-prev);
      prev=m;
    }
    if(u!==0&&v!==0&&(u+v)%p===0){
      unitCancels++;
      if(examples.length<10)examples.push([p,m,n]);
    }
  }
}
console.log({primes,pairs,harmonicHits,unitCancels,minGap,examples});
~~~

Output: 2,260 primes, 533 reflected pairs checked, zero harmonic
hits among those strict pairs, and hence zero simple within-pair
cancellations. The already-known cancellations in full partial sums
are not contradicted: they need not occur inside a single reflected pair.
