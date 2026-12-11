# When a pinned tournament ladder can escape an odd-prime fold

This is a continuation of [the individual odd-prime clocks and 13-adic fold](https://github.com/eliottcassidy2000/math/commit/3ae501fd608fec52925eaed92957a283b402939a) and [the restricted 5/7 charts](heraclitus_chanpak_ladder_exact_five_seven_adic_images_20261211.md), for the lower Hamilton count \(H(k)\) in Euclid's physical \(+2\) switch. This note gives a general regular-branch escape criterion, closes the apparent early hazard at 29, and finds a different forced fold at 41 that needs a five-adic pin. This only concerns finite output addresses on the fixed ladder, not a construction of an absolute shtuka or an exact placement of all Hamilton counts.

## When a parameter congruence cannot force a fold

For \(p\ge11\), the full branch period can be taken as \(M=p-1\). The slope before multiplication by the step \(M\), modulo \(p\), is
\[
s(k)=-10+D\,4^k+F\,9^k,\qquad D=4284/25,\quad F=59928/175.
\]
Let \(T\) be the least common multiple of the orders of the bases with nonzero coefficients in this slope (not necessarily all the bases of \(H\)). Then for any pinned parameter progression \(k\equiv a\bmod C\):

* If \(T\nmid C\), at least a third of the accessible slope lanes are regular, rounded up in number. If also \(p\nmid C\), this progression attains every \(p\)-adic residue at every finite depth.
* If \(T\mid C\), the slope is fixed at \(s(a)\), regular or critical as appropriate.

In fact write the slopes along the orbit as \(-10+d\alpha^j+f\beta^j\), where \(\alpha=4^C,\beta=9^C\). Combine equal frequencies, including 1. This sequence is nonzero whenever some active frequency is nontrivial: if only one active nontrivial frequency occurs its coefficient is nonzero, unless it consists of both terms and they cancel, in which case the remaining constant is \(-10\ne0\). If two distinct nontrivial frequencies occur they have nonzero coefficients. There are at most three distinct frequencies; the Vandermonde determinant then precludes three consecutive zeros (cyclically as well). Divide the number of windows of length three by 3. A regular slope lane can be intersected with an \(M\)-lane by generalized CRT; the resulting step \(\mathrm{lcm}(C,M)\) is still a \(p\)-unit if \(p\nmid C\). The analytic branch isometry then gives the claimed full dial. Thus a missing divisor of the *slope* period can rescue a prime address, even when other parts of the full count have larger periods.

## What a further parameter pin does to a fold

On an \(M\)-lane with a nondegenerate fold, the known analytic normal form is
\[
H(r+Mx)=\gamma+pc\,\phi(x)^2
\]
with \(c\) a unit, \(\phi\) a bijective isometry, and \(\phi(x_*)=0\) at the critical input. Restrict \(x\) to \(x_0+p^v\mathbb Z_p\). If the ball contains \(x_*\), the output is precisely \(\gamma+c p^{2v+1}\mathbb Z_p^2\), where \(\mathbb Z_p^2\) here denotes the **set of squares**. Otherwise put \(h=v_p(x_0-x_*)<v\). The output is the **whole** disk \(H(r+Mx_0)+p^{v+h+1}\mathbb Z_p\). Indeed, the isometry carries the input ball to \(w_0+p^v\mathbb Z_p\) with \(v_p(w_0)=h\). On this ball the linear term \(2w_0p^v t\) of the square dominates \(p^{2v}t^2\); after their common scale is removed, the linear coefficient is a unit and the quadratic coefficient is divisible by \(p\). The folded ball and its neighboring regular disks are therefore different tests when a larger prime's period fixes a low parameter digit.

## 29 escapes earlier output pins, but 41 does not

For \(29\) the slope period is 14 and the only critical slope lane is \(k\equiv3\bmod14\). Nevertheless every attainable combination of finite output pins at \(2,3,5,7\) extends by **any** 29-adic finite target. To prove it, begin with a witness with the prescribed lower-prime addresses. If its slope at 29 is already regular, preserve all lower-prime addresses by a period consisting only of powers of \(2,3,5,7\) and include 14; this step is a 29-unit. Otherwise \(k\equiv3\bmod7\). In each \(7\)-adic lane \(k=b+3j\), the values of \(j\bmod7\) with \(k\equiv3\bmod7\) are \(1,3,5\) for \(b=0,1,2\), respectively; none is the derivative root (\(5,4,1\), respectively). Each is paired under the quadratic reduction with a *different* simple root for the same output modulo 7. Hensel makes both input disks surject onto that same output disk at all finite depths. Switch to the other input disk to preserve the entire prescribed 7-adic address and leave the critical 29 lane; keep sufficiently precise parameter digits at \(2,3,5\) unchanged by CRT. That preserves their outputs: directly from the exponential expression the eventual periods are powers of 2 at 2, powers of 3 at 3, and divisors of \(2\cdot5^t\) at 5 for sufficiently large \(t\). Likewise the 7 clock only needs \(3\cdot7^t\).

For \(41\), the base orders at 4 and 9 are 10 and 4, so the full period may be taken as 20 (the base 16 is a square of 4). The slope's sole critical lane modulo 20 is \(6\). In the stable range \(H(k)\equiv3\bmod8\) iff \(k\equiv2\bmod4\): for \(k\ge2\) the powers of 4 and 16 make no contribution modulo 8 with their odd denominators, and the remaining terms have period 4 modulo 8 (check the coefficients using numerator modulus \(16\) for the 2-part of the common denominator), with residues \(7,1,3,5\) at \(k=4,5,6,7\). On the even 5-adic lane \(k=2j\), the residue \(3\) has exactly one preimage \(j\equiv3\bmod5\) using the earlier chart. Thus
\[
H(k)\equiv3\bmod40\quad\iff\quad k\equiv6\bmod20.
\]
In this sole allowed lane,
\[
H(6+20x)\equiv1097+41(5x+13x^2)\pmod{1681}.
\]
The coefficients can be computed from \(x=0,1,2\), since the first normalized polynomial is at most quadratic by the good-prime expansion. It has critical input \(x_*\equiv14\bmod41\). Hence the exact allowed output is a fold with center \(\gamma\equiv851\bmod1681\) and unit \(13\): modulo \(41^2\) only **21 residues** survive, namely \(851+41\cdot13y^2\). Without the five-adic pin, every congruence in the two/three parameter alone leaves some regular 41 lane by the first criterion. This is the first prime after 13 at which attainable \(2,3,5,7\) output pins can force a restriction: \(17,19,23,31,37\) have no critical slopes by exact enumeration, and 29 is covered above. This assertion is about adding one odd prime with no intervening good-prime output pins.

## Archive draws

* [Nonlinear cyclotomic cuff quotients](https://github.com/eliottcassidy2000/math/commit/b949c63bde59b58d2b6a62723e9ccc795b35acae) suggested keeping the period of the observed function, not of the entire ambient model. Here the slope period forgets the pure 16 term.
* [The Jacobian-one Collatz lift and normalized height](https://github.com/eliottcassidy2000/math/commit/b1a7c652d0926142f633f5929baeaf6217ab2b40) suggested separating local branch selection from the output scale. At the fold the exact loss is \(v+h+1\) off-center and \(2v+1\) on-center; neither implies polynomial Keller invertibility.
* [Prime-prefix decoding of tournament heights](https://github.com/eliottcassidy2000/math/commit/10f75b2abdef2797b5d25604838fc6bb5219c5d3) suggested checking what information a prime read can actually lock. At 29 the two seven-adic preimages retain the same observed value but different slope lanes.

The new arbitrary-width contact layer is a natural next test: compute the active derivative periods for a contact-width variable, and check whether one such free variable can restore a regular branch while the physical +2 and the earlier finite addresses stay fixed. This note does not presume it can.

## Exact JavaScript replay

The replay uses Lagrange's modular count routine and independently checks 1,651 accessible slope cosets and 70,904 addresses, including resolved versus unresolved balls at the 41-fold.

```js
const A=-445n,B=-10n,C=331066n,D=4284n,E=66378969n,F=59928n,G=240768n;
const pow=(x,k,p)=>{let r=1n;for(;k;k>>=1n,x=x*x%p)if(k&1n)r=r*x%p;return r};
const m=(x,p)=>(x%p+p)%p, v=(x,y,p)=>m(x*pow(y,p-2n,p),p);
const prime=n=>n>1&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d);
function scan(p){
 const M=p-1n,p2=p*p,qa=(pow(4n,M,p2)-1n)/p,qb=(pow(9n,M,p2)-1n)/p;
 let out=[],a=1n,b=1n;
 for(let r=0n;r<M;r++){
  const dd=v(D,25n,p)*a,ff=v(F,175n,p)*b,s=m(B+dd+ff,p);
  if(!s){
   const t=m(dd*qa+ff*qb,p),exact=Hscaled(r+M,p2)-Hscaled(r,p2), Q=m(exact,p2)/p;
   out.push([Number(r),Number(t),Number(m(Q-M*t,p))]);
  }
  a=a*4n%p;b=b*9n%p;
 }
 return {p:Number(p),crit:out};
}
const den=36750n, exp=[[1n,-445n,6n,false],[1n,-10n,1n,true],[4n,331066n,375n,false],[4n,4284n,25n,true],[9n,66378969n,12250n,false],[9n,59928n,175n,true],[16n,240768n,49n,false]];
function Hscaled(k,P){const p=den*P;return m(exp.reduce((s,[b,c,d,t])=>s+c*(den/d)*(t?k:1n)*pow(b,k,p),0n),p)/den}


function ord(b,p){
 b=BigInt(b);p=BigInt(p);let u=b,j=1;
 while(u!==1n){u=u*b%p;j++;}return j;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
const slope=(r,p)=>m(-10n+v(D,25n,p)*pow(4n,r,p)+v(F,175n,p)*pow(9n,r,p),p);
function peri(p){
 const P=BigInt(p);
 return lcm(m(D,P)===0n?1:ord(4,p),m(F,P)===0n?1:ord(9,p));
}
const assert=(a,msg)=>{if(!a)throw Error(JSON.stringify(msg))};
let cosets=0, addresses=0;
for(let p=11;p<240;p++)if(prime(p)){
 const P=BigInt(p),T=peri(p);
 for(let d=1;d<T;d++)if(T%d===0)for(let r=0;r<d;r++){
  const a=Array.from({length:T/d},(_,j)=>slope(BigInt(r+j*d),P));
  assert(a.filter(x=>x!==0n).length>=Math.ceil(a.length/3),["orbit",p,d,r]);
  for(let i=0;i<a.length;i++)assert(a[i]||a[(i+1)%a.length]||a[(i+2)%a.length],["triple",p,d,r]);
  cosets++;
 }
}
for(const p of [17n,19n,23n,31n,37n])assert(scan(p).crit.length===0,["early",Number(p)]);
assert(peri(29)===14&&scan(29n).crit.map(z=>z[0]).join()==="3,17","29-critical");
assert(peri(41)===20&&scan(41n).crit.map(z=>z[0]).join()==="6,26","41-critical");
const criticalJs=[5,4,1];
for(let b=0;b<3;b++){
 const entries=Array.from({length:7},(_,j)=>Number(Hscaled(BigInt(b+3*j),7n)));
 const j=entries.findIndex((_,j)=>(b+3*j)%7===3);
 const pair=entries.findIndex((h,l)=>l!==j&&h===entries[j]);
 assert(pair>=0&&pair!==criticalJs[b]&&j!==criticalJs[b],"regular alternative at 7");
}
for(let k=2n;k<222n;k++){
 assert((Hscaled(k,40n)===3n)===(k%20n===6n),"40 pin");
 addresses++;
}
const P=41n, M=20n, r=6n, start=1097n;
for(let x=0n;x<P;x++){
 const z=Hscaled(r+M*x,P*P);
 assert(z===m(start+P*(5n*x+13n*x*x),P*P),"first fold");
 addresses++;
}
for(const depth of [2n,3n]){
 const Q=P**depth,N=P**(depth-1n);
 const hist=new Map(),want=new Map();
 function bump(a,k){a.set(k,(a.get(k)??0)+1);}
 for(let x=0n;x<N;x++){bump(hist,Hscaled(r+M*x,Q));addresses++;}
 const centers=[...hist].filter(([,a])=>a%2);
 assert(centers.length===1,"unique center");const [c]=centers[0];
 assert(c%(P*P)===851n,"center lift");
 for(let x=0n;x<N;x++)bump(want,m(c+P*13n*x*x,Q));
 assert(hist.size===want.size&&[...want].every(([k,v])=>hist.get(k)===v),"fold multiplicities");
}
const Q=P**4n;
for(let x0=0n;x0<P;x0++){
 const got=new Set();
 for(let t=0n;t<P*P;t++){got.add(Hscaled(r+M*(x0+P*t),Q));addresses++;}
 if(x0===14n){
  assert(got.size===21&&[...got].every(z=>z%P**3n===Hscaled(r+M*x0,Q)%P**3n),"center ball");
 }else assert(got.size===1681&&[...got].every(z=>z%P**2n===Hscaled(r+M*x0,Q)%P**2n),"off-center ball");
}

assert(cosets===1651&&addresses===70904,"replay count");
({cosets,addresses});
```
