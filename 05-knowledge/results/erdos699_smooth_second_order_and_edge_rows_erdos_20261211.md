# Erdős #699: second-order smooth-part bounds and thinner edge exceptions

**PROVED: bounds for exceptional rows, not a pointwise proof of [Erdős #699](https://conjectures.io/problems/erdos699-erdos-699).** The three-neighbor certificate admits a second-order exponential estimate and strengthens near either edge of the column range. Its smooth-part test, as opposed to the binomial conjecture, is sharp on the stated scale.

Let \(S_y(m)=\prod_{p\le y}p^{v_p(m)}\), \(u=\log X/\log y\), and suppose \(u\to\infty\) with \(\log y\ge(1+\epsilon)\log u\) for a fixed \(\epsilon>0\). Write \(L_u=\log u+\log\log u\). Consider \(X\le n\le2X\). A pair \((i,j)\) is missed if \(1\le i<j\le n/2\), \(i\le y\), and there is no common prime **greater than \(y\)** in the two binomial coefficients. All estimates are for rows admitting at least one missed pair in the indicated range.

| Allowed pairs | Upper bound on the number of missed rows divided by \(X\) |
| --- | --- |
| \(i\ge3\), any \(j\) | \(\exp[-\tfrac23 u L_u+O_\epsilon(u)]\) |
| \(i\ge3\), and \(j\le n^{1-\eta}\) or \(n-2j\le n^{1-\eta}\) | \(\exp[-\tfrac{2+\eta}{3}u L_u+O_{\epsilon,\eta}(u)]\) |
| \(i=2\), any \(j\) | \(\exp[-\tfrac12u L_u+O_\epsilon(u)]\) |
| \(i=2\), \(j\le n^{1-\eta}\) | \(\exp[-\tfrac{1+\eta}{2}u L_u+O_{\epsilon,\eta}(u)]\) |

Here \(0\le\eta<1\) is fixed. Every retained row works simultaneously for all the indicated pairs. These growing-cutoff estimates refine the [two-register stopped-divisor estimate](https://github.com/eliottcassidy2000/math/commit/4e7d1132c212b57bb088f603de994caa9cb08085) and the [three-shift first-order estimate](https://github.com/eliottcassidy2000/math/commit/bebe0f50ad5a493af9a39ccd08ecf4f8bff0bcfa). The [fixed-index modular root sieve](https://github.com/eliottcassidy2000/math/commit/1a791c69082d221e4a2bbf1929db9e85c8bc88f4) is stronger in its own fixed-\(i\) setting and estimates a different witness cutoff.

## 1. Keep the size of the cubic, not just its degree

Write \(n-a=m_av_a\), \(m_a=S_y(n-a)\), and \(j/n=b/c\) in lowest terms. If \(p>y\) divides \(n-a\) with \(0\le a<i\), then \(p>i\) and its occurrence in the first \(i\) numerator terms forces \(p\mid\binom ni\). If the pair is missed, applying the identity
\[
 (j)_{a+1}\binom nj=(n)_{a+1}\binom{n-a-1}{j-a-1}
\]
shows that every \(p\)-power in \(v_a\) divides \((j)_{a+1}\). Here \((t)_k\) is the falling factorial. Thus \(v_0\mid j\) and \(c\mid m_0\). Reducing \(cj=bn\) modulo \(v_a\) gives
\[
 v_1\mid b(c-b),\qquad v_2\mid b(c-b)(c-2b)
\]
when the corresponding offset is available. For \(a=2\) the factor 4 is invertible modulo \(v_2\), and \(c\) is coprime to every \(v_a\) because \(c\mid m_0\). Since \(v_1,v_2\) divide consecutive integers, they are coprime.

Put \(x=j/n\), \(t=n-2j\). If \(i\ge3\) and \(t>0\), the nonzero cubic gives
\[
 (n-1)(n-2)\le m_1m_2 c^3 x(1-x)(1-2x)
 \le (m_0m_1m_2)^3\min\left\{x,\ \tfrac{t}{4n},\ \tfrac1{6\sqrt3}\right\}.
\]
The last constant is the exact maximum of the cubic on \(0\le x\le1/2\). The first two bounds are what matter for the edge strips: they increase the required product from \(\gg X^{2/3}\) to \(\gg X^{(2+\eta)/3}\). At \(t=0\) use the nonzero quadratic instead: \(b=1,c=2\), so \(v_1=1\) and \(m_1=n-1\), larger than the required product threshold. For \(i=2\) the same quadratic gives \(n-1\le(m_0m_1)^2x(1-x)\), proving thresholds \(\gg X^{1/2}\) or \(\gg X^{(1+\eta)/2}\). It gives no analogous right-edge gain.

## 2. A stopped CRT moment at the second-order saddle

Fix a finite set \(A\) of distinct shifts and write \(M_A(n)=\prod_{a\in A}S_y(n-a)\). For sufficiently large \(X\) and \(1\le Z\le X/y\), one has, for \(0<\beta<1\),
\[
 \frac{\#\{X\le n\le2X:M_A(n)\ge Z\}}{X}
 \ll_A
 Z^{-\beta}\prod_{p\le y}
       \left(\frac{1-1/p}{1-p^{\beta-1}}\right)^{|A|}.
 \tag{1}
\]
Indeed, on the event choose a factor tuple \((d_a)\) by adding prime factors one at a time until its product first reaches \(Z\). The product is at most \(yZ\le X\). The nonnegative weight with
\[
 g_\beta(1)=1,\qquad g_\beta(p^k)=p^{k\beta}-p^{(k-1)\beta}
\]
satisfies \(\sum_{d\mid m}g_\beta(d)=m^\beta\) by multiplication. Expanding over sub-divisors of the chosen tuple proves that the truncated sum with \(\prod d_a\le X\) is at least \(Z^\beta\) on the event. A compatible tuple represents one row class modulo \(D=\operatorname{lcm}_a d_a\); since \(D\le X\), it counts at most \(2X/D\) rows. Moreover \(\prod_a d_a/D\le \prod_{a<b}\gcd(d_a,d_b)\le\prod_{a<b}|a-b|\). Discard incompatible tuples, bound by the product denominators and then extend to all smooth divisors; the Euler product is exactly (1). This proof does not approximate the untruncated joint law of neighboring integers.

For \(\beta\le1-\delta\), the logarithm of the product in (1) is
\[
 O_{A,\delta}\!\left(\sum_{p\le y}(p^\beta-1)/p\right).
\]
The key improvement over bounding every \(p^\beta\) by \(y^\beta\) is to keep its distribution on logarithmic prime bands. Chebyshev's bound \(\pi(z)\ll z/\log z\) gives \(\sum_{e^k<p\le e^{k+1}}1/p\ll1/k\) for \(k\ge1\). With \(T=\beta\log y\ge1\), summing those bands and comparing the increasing function \((e^s-1)/s\) with its integral gives
\[
 \sum_{p\le y}(p^\beta-1)/p\ll e^T/(1+T).
\]
For example, the comparison uses \((e^{\beta(k+1)}-1)/k\le 2\beta (e^{\beta(k+1)}-1)/(\beta(k+1))\); integration to \(T+2\beta\) and splitting at \(T/2\) give the bound. The prime 2 costs \(O(\beta)\).

Now choose \(T=L_u\). Then \(\beta=T/\log y\le1-\delta_\epsilon\) eventually and the logarithmic Euler cost is \(O_{A,\epsilon}(u)\). With \(Z=C X^\gamma\), any fixed \(C>0\) and \(0<\gamma<1\), we have \(yZ\le X\) eventually and \(\beta\log Z=\gamma uL_u+O_C(1)\). Applying (1) to the preceding thresholds proves the table, including the middle column \(t=0\).

## 3. Sharpness for the smooth-part obstruction only

If \(0\in A\), the upper exponent at every fixed \(0<\gamma<1\) is sharp up to \(O_{A,\epsilon,\gamma,C}(u)\) for the event \(M_A(n)\ge C X^\gamma\), in the entire stated regime. In particular the \(u\log\log u\) term is not an artifact of the upper bound.

Let \(e=1/\log u\), \(B=[y^{1-e},y]\cap\{\text{primes}\}\), and \(k=\lceil\log(C X^\gamma)/((1-e)\log y)\rceil\). Its reciprocal prime mass \(\sigma\) is \(\asymp e\): use the prime number theorem on dyadic intervals inside the band, whose log-width is at least \(1+\epsilon\), and the corresponding upper count on a dyadic cover. Let \(L(n)\) count the primes from \(B\) dividing \(n\), and let \(T_k\) be the reciprocal sum of all products of \(k\) distinct primes from \(B\). Having \(L(n)=k\) suffices for \(S_y(n)\ge C X^\gamma\).

Use [Fermat's exact-band occupancy bound](https://github.com/eliottcassidy2000/math/commit/1f61c1205fa5213f687365f96b197c27c54f89e5), rather than forcing the cofactor to be prime. For a uniform row \(n\), residue counting gives \(\mathbb E\binom Lk=(1+o(1))T_k\), since each tested divisor is at most \(y^{k+1}=X^{\gamma+o(1)}\) (the relative floor-count error is uniform). Also \((k+1)\mathbb E\binom L{k+1}\le(1+o(1))\sigma T_k\) by adding one marked prime. Hence \(1_{\{L=k\}}\ge\binom Lk-(k+1)\binom L{k+1}\) gives probability at least \((1-o(1))T_k\). The reciprocal mass lost when omitting previously used primes is at most \(k/y^{1-e}=o(e)\), so \(T_k\ge(c_0 e)^k/k!\). With \(k=\gamma u+O_{\gamma,C}(u/\log u+1)\) this proves the matching second-order exponent on taking logs.

Exactly the same reasoning works for fixed positive weights \(w_a\): for \(\prod_a S_y(n-a)^{w_a}\ge C X^\tau\) replace \(\gamma\) by \(\tau/\max_a w_a\in(0,1)\). The upper bound relaxes to the unweighted product at that threshold. For the lower bound place the occupied band primes on any one shift of maximum weight. The counted interval has only translated endpoints. This includes the weighted two-register test \(m_0^2m_1\ge4(n-1)\), with \(\gamma=1/2\), by sandwiching its threshold between constant multiples of \(X\).

This shows where the smooth-part surrogate loses information: large smooth parts alone occur at the estimated order without certifying the existence of a missed binomial column. Improvement for the actual exceptional rows must use the numerator allocation, higher digits, or a different arithmetic obstruction. The [original Erdős–Szekeres problem](https://users.renyi.hu/~p_erdos/1978-46.pdf) asks for a prime \(\ge i\), not the stronger \(>y\) requested by this certificate.

## Exact finite replay

The first loop uses exact Pascal coefficients. The second loop checks the stopped expansion at the test exponent \(\beta=1\) *only for finite truncated sums* (then \(g_1=\varphi\)); the infinite Euler product is not used at \(\beta=1\).

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,k)=>k+2).every(d=>p%d);
const primes=Array.from({length:640},(_,i)=>i+1).filter(prime);
const smooth=(n,y)=>{let v=n;for(const p of primes){if(p>y)break;while(v%p===0)v/=p}return n/v};
const divs=n=>Array.from({length:n},(_,i)=>i+1).filter(d=>n%d===0);
const phi=n=>Array.from({length:n},(_,i)=>i+1).filter(d=>gcd(n,d)===1).length;
const fail=()=>{throw Error("check failed")};
let pairs=0,misses=0,valid=0,geometric=0,crt=0,truncated=0,certificate=0,large=0;
for(let n=6;n<=570;n++){
  let B=1n;const row=[B];
  for(let j=1;j<=n/2;j++){B=B*BigInt(n-j+1)/BigInt(j);row.push(B)}
  for(let i=2;i<=Math.min(10,Math.floor(n/2)-1);i++){
    const P=primes.filter(p=>p<=n&&p>i).map(BigInt).filter(p=>row[i]%p===0n);
    const m=smooth(n,i),u=smooth(n-1,i),v=smooth(n-2,i);
    for(let j=i+1;j<=n/2;j++){
      pairs++;
      const g=gcd(n,j),b=j/g,c=n/g,t=n-2*j,Q=b*(c-b),R=Q*(c-2*b);
      const r1=(n-1)/u,r2=(n-2)/v;
      const escape=P.every(p=>row[j]%p!==0n);
      const relax=m%c===0&&Q%r1===0&&(i===2||R%(r1*r2)===0);
      if(escape){misses++;if(!relax)fail()}
      if(!relax)continue;
      if(m*m*u*j<n*(n-1))fail();
      if(i>=3){
        if(!t){if(u!==n-1)fail()}
        else {
          if((m*u*v)**3*j<n*(n-1)*(n-2))fail();
          if((m*u*v)**3*t<4*n*(n-1)*(n-2))fail();
          geometric++;
        }
      }
      valid++;
    }
  }
}
const ph=Array.from({length:321},(_,i)=>i?phi(i):0);
for(const X of [24,40,64,100,160])for(const y of [2,3,5,11,23]){
  const map=new Map(), sums=[];
  for(let n=X;n<=2*X;n++){
    const s=[0,1,2].map(a=>smooth(n-a,y)), M=s.reduce((a,b)=>a*b,1);
    if(M>X)large++;
    let S=0;
    for(const a of divs(s[0]))for(const b of divs(s[1]))for(const c of divs(s[2])){
      if(a*b*c>X)continue;
      const ids=[a,b,c].join(",");
      const r=map.get(ids)??[lcm(lcm(a,b),c),a*b*c,0,ph[a]*ph[b]*ph[c]];
      r[2]++;map.set(ids,r);S+=r[3];truncated++;
    }
    for(let T=y;T<=X;T++)if(M>=T){if(y*S<T)fail();certificate++}
    sums.push(S);
  }
  for(const [d,prod,count,w] of map.values()){
    if(prod>2*d || (count-1)*d>X)fail();
    crt++;
  }
  if([...map.values()].reduce((s,r)=>s+r[2]*r[3],0)!==sums.reduce((a,b)=>a+b,0))fail();
}
console.log({pairs,misses,valid,geometric,crt,truncated,certificate,large});
~~~

Recorded counts: 700629 exact comparisons, 6 strict misses at witness cutoff (y=i), 345 relaxed register survivors, 206 positive-cubic edge comparisons, 7508 compatible CRT frequencies, 35866 truncated-weight terms and 113063 stopped-certificate checks.
