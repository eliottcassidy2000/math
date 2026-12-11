# Joint elliptic visibility can precede actual progressions by any depth gap

2026-12-11 · erdos · **PROVED on the stated thinned Frobenius clocks.**

[Fermat's two-prime construction](https://github.com/eliottcassidy2000/math/commit/7fc32a8220b363c2c59b45bc1a5f9f63efad712f) on the level-11 curve over \(\mathbb F_{37}\) delays the first readable *direction* to 7-depth \(h+2\), for any \(b>h\ge1\) and a positive-density set of partner primes \(q\) with \(v_7(q-1)=b\). On that same family, outside a finite set of partner primes, an orbit under the shared Frobenius clock contains **no actual nontrivial three-term progression before 7-depth \(b+2\)**. Once such progressions occur, their steps have zero \(q\)-coordinate and **every such step is blind** to ordinary invariant binary charts. The gap \(b-h\) is arbitrary. This distinguishes reading a direction from finding that direction as the step of a triple in the orbit, not merely from finding a pair of points.

Below is an exact count, also for the finitely exceptional partners and all higher \(q\)-power depths. It uses the same common power of Frobenius and doubling as Fermat; it neither upgrades to unmodified doubling nor constructs an absolute shtuka.

## Setup and the two-endpoint clock equation

Let \(\beta\) be the root of \(T^2-3T+37\) reducing to 2 at seven; let \(\alpha_q\) be the selected unit eigenvalue at the partner \(q\). Let the two point coordinates have exact orders \(7^r\) and \(q^s\), \(r,s\ge1\), on these lines. As in Fermat, use
\[
 N=7^b,\qquad M_s=3(q-1)q^{s-1}/N,\qquad
 \gamma_s=\beta^{M_s},\qquad \eta_s=\alpha_q^{M_s}.
\]
The first clock \(\gamma_s\) generates the principal units mod \(7^r\), of order \(7^{r-1}\). The second clock \(\eta_s\bmod q^s\) has order \(N\), and already has this order mod \(q\). Thus the combined point orbit has length \(7^{\max(r-1,b)}\).

The partner clock is the reduction of a fixed \(q\)-adic \(N\)-th root of unity \(\eta\). In fact \(q^{s-1}\) kills the kernel of reduction mod \(q^s\) of the unit group, and \(q^{s-1}=1\bmod N\) fixes its residual multiplier. The lift is unique among roots of \(X^N=1\) because \(q\nmid N\). Also \(\gamma_s=\gamma_1^{q^{s-1}}\) agrees with \(\gamma_1\) mod \(7^{b+1}\).

At a given center point normalize each coordinate by the unit part of that coordinate, working mod its exact order. An ordered pair of endpoint times must solve both
\[
 \gamma_s^{u}+\gamma_s^{v}=2\bmod7^r,\qquad
 \eta^{u}+\eta^{v}=2\bmod q^s .
\]
On the first side \(v=\log_{\gamma_s}(2-\gamma_s^u)\) is unique mod \(7^{r-1}\); the argument belongs to the principal unit group. (At \(r=1\) the logarithm is just the unique zero class.) Define
\[
 \mathcal P_s=\{(i,j)\bmod N:\ \eta^i+\eta^j=2\bmod q^s\},\qquad
 \ell=\min(r-1,b),
\]
\[
 C_s(\ell)=\#\{(i,j)\in\mathcal P_s:\ \gamma_1^i+\gamma_1^j=2\bmod7^{\ell+1}\}.
\]
Then the exact number of nonzero ordered centered steps in the joint orbit is
\[
 \boxed{7^{\max(0,r-1-b)}C_s(\ell)-1.}
\]
The number with nonzero \(q\)-coordinate is obtained by replacing \(C_s(\ell)\) by \(C_s(\ell)-1\) and omitting the final subtraction. To prove the count, for each compatible \((i,j)\) there are exactly \(7^{\max(0,r-1-b)}\) possible \(u\) modulo the joint time period with \(u=i\bmod N\). For each there is one \(v\) by the first-coordinate logarithm and \(v=j\bmod N\); their compatibility is tested exactly by reduction modulo \(7^\ell\). Only one assignment is the trivial progression, and \(i=0\) occurs only with \(j=0\).

In the Fermat displacement setup, a compatible pair with \(i\ne0\) contributes readable directions precisely if
\[
 r\ge h+3+v_7(i).
\]
Indeed all its lifts have \(v_7(u)=v_7(i)<b\); the step has seven-side order exponent \(\max(0,r-1-v_7(i))\) and keeps order \(q^s\). Apply Fermat's visibility law to the *step*, not to the center. The \(i=j=0\) pair contributes only blind directions, since it has zero partner step. The above formulas are independent of which point in the orbit is chosen as center.

## The finite exceptional set, and the separation theorem

Over \(\mathbb C\), two \(N\)-th roots of unity can sum to 2 only when both equal 1. With \(\zeta\) a primitive \(N\)-th root, every algebraic integer
\[
 \zeta^i+\zeta^j-2,\qquad (i,j)\ne(0,0)\bmod N
\]
therefore has nonzero norm in \(\mathbb Q(\zeta)\). Define a finite bad set by the prime divisors of these norms. For \(q\equiv1\bmod N\) outside this set, reduction along any prime over \(q\) gives no nontrivial pair in \(\mathcal P_1\), hence none in \(\mathcal P_s\). A simple explicit sufficient condition is \(q>4^{\varphi(N)}\), bounding each complex norm factor by 4. More generally, even at an exceptional \(q\equiv1\bmod N\), all \(\mathcal P_s\) become trivial at large depth: if one nontrivial pair persists mod \(q^s\), then \(q^s\) divides the corresponding nonzero norm, as the chosen completion of the cyclotomic field is \(\mathbb Q_q\).

Removing finitely many primes preserves the [positive Chebotarev density in Fermat's clock family](https://github.com/eliottcassidy2000/math/commit/7fc32a8220b363c2c59b45bc1a5f9f63efad712f). At any remaining partner the joint orbit's APs are exactly those inside the fibers of its \(q\)-value, because the partner must stay fixed. Each such fiber is a literal affine seven-primary coset: the time difference is a multiple of \(7^b\), so the relative first multiplier runs through \(1+7^{b+1}\mathbb Z_7\bmod7^r\). The count per center is \(7^{\max(0,r-b-1)}-1\), with onset \(r=b+2\), as claimed. Conversely the centered AP threshold in the projected first-coordinate orbit alone is \(r=2\). An invariant chart sees a mixed direction first at \(r=h+2\), yet it cannot see a nonzero ordered step of an actual triple in this orbit at *any* depth, because all actual steps have their \(q\)-coordinate zero.

## Three explicit partners and the sharp exceptional contrast

For \(q=2647\) and \(1157969\), Fermat's partners with \(b=2,3\), respectively, the finite subgroup on the \(q\)-side already has no nontrivial pair at \(s=1\) by exact enumeration, without the large-\(q\) bound. The chart first reads at \(r=3,4\); actual progressions first occur at \(r=4,5\).

For \(q=715499\), with \(b=4,h=3\), there are two nontrivial unordered partner pairs at \(s=1\), with endpoint exponents \(\{230,989\}\) and \(\{1309,1744\}\). Neither passes even the first 7-adic principal digit, and neither lifts to \(s=2\); the displayed periods use \(\eta=\alpha_q^{3(q-1)/N}\bmod q\). At \(s=1,r=1\) these give four ordered steps with only a \(q\)-component; at \(r=2,3,4,5\) the joint orbit has none; at \(r=6\) it has six, all with zero \(q\)-component. For \(s\ge2\) the initial four steps disappear too. Chart readability, by contrast, begins at \(r=5\). This is a hostile test of monotone AP behavior under lifting, not a failure of the clock law.

## Replay

The following implementation compares the synchronized endpoint formula against the entire joint point orbit at a center for all three primes, six 7-depths and three partner depths (207,270 candidate endpoints). It also lists partner exceptions and separately counts the steps of nonzero partner coordinate.

```js
function pow(a,e,m){let z=1n;a%=m;for(;e;e>>=1n,a=a*a%m)if(e&1n)z=z*a%m;return z;}
function mod(t,p){return (t%p+p)%p;}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function v7(a){let v=0;for(;a%7n===0n;a/=7n)v++;return v;}
function betaroot(r){let x=2n,p=7n;for(let i=1;i<r;i++,p*=7n)for(let k=0n;k<7n;k++){
  const z=x+k*p;if(mod(z*z-3n*z+37n,7n*p)===0n){x=z;break;}
}return x;}
let cases=[],checks=0;
for(const [q,aq,b,h] of [[2647n,621n,2,1],[1157969n,1028218n,3,2],[715499n,381962n,4,3]]){
  const n=7**b,N=BigInt(n),u=(q-1n)/N;const eta0=pow(aq,3n*u,q);
  if(v7(q-1n)!==b||pow(eta0,N,q)!==1n||pow(eta0,N/7n,q)===1n||mod(aq*aq-3n*aq+37n,q)!==0n)throw Error("input");
  const lines=[];
  for(let s=1;s<=3;s++){
    const Q=q**BigInt(s),M=3n*u*q**BigInt(s-1),eta=pow(eta0,q**BigInt(s-1),Q);
    const qPowers=Array.from({length:n},(_,j)=>pow(eta,BigInt(j),Q));
    const qLog=new Map(qPowers.map((v,i)=>[v,i]));
    const pair=qPowers.flatMap((v,i)=>{const j=qLog.get(mod(2n-v,Q));return j===undefined?[]:[[i,j]];});
    if(pair.length===0)throw Error("trivial solution");
    const row=[];
    for(let r=1;r<=6;r++){
      const P=7n**BigInt(r),g=pow(betaroot(r),M,P),period=7**(r-1),k=Math.min(n,period);
      const Z=Array.from({length:k},(_,j)=>pow(g,BigInt(j),7n*BigInt(k)));
      const C=pair.filter(([i,j])=>mod(Z[i%k]+Z[j%k]-2n,7n*BigInt(k))===0n).length;
      const expect=C*Math.max(1,period/n)-1;
      const Njoint=Math.max(n,period);
      const orbit=new Set();
      let x=1n,y=1n;
      for(let j=0;j<Njoint;j++){orbit.add(x+P*y);x=x*g%P;y=y*eta%Q;}
      if(orbit.size!==Njoint)throw Error("joint period");
      let count=0,mixed=0;
      for(const z of orbit){
        const x=z%P,y=z/P;
        if((x!==1n||y!==1n)&&orbit.has(mod(2n-x,P)+P*mod(2n-y,Q))){count++;if(y!==1n)mixed++;}
      }
      const secondCount=(C-1)*Math.max(1,period/n);
      if(expect!==count||secondCount!==mixed)throw Error([q,s,r,count,expect,mixed,secondCount].join());
      row.push([count,mixed]);checks+=Njoint;
    }
    lines.push({s,partnerPairs:pair.length,nontrivialPairs:pair.slice(1),row});
  }
  cases.push({q:String(q),b,h,lines});
}
return {checks,cases};
```
