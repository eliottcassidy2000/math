# Two individually onto odd clocks can fail jointly after a precise number of digits

This concerns the alternating physical \(+2\) ladder and the Hamilton count \(H(k)\) of its lower endpoint. [Lagrange](https://github.com/eliottcassidy2000/math/blob/3ae501fd608fec52925eaed92957a283b402939a/05-knowledge/results/lagrange_chan_pak_odd_prime_clocks_and_13_adic_fold_20261211.md) and [Hardy](https://github.com/eliottcassidy2000/math/blob/8de459437058910efe3f4f78b3cb1942d0878eff/05-knowledge/results/hardy_chan_pak_exact_cross_prime_phase_obstruction_20261211.md) identified a critical larger-prime phase under a prescribed parameter pin. Here the extra pin comes from the **output of another onto odd-prime clock**. This makes the precise failure depth visible.

## Phase-lock threshold

Let \(p<q\) be primes at least 11. Impose \(k\equiv k_0\bmod K\), \(p,q\nmid K\). Assume \(K\) fixes the full tame phase of \(4,9\) at \(p\), and that phase is regular. Let \(L_q=\mathrm{lcm}(\mathrm{ord}_q(4),\mathrm{ord}_q(9))\), and assume both active coefficients at \(q\) are units. Suppose
\[
 L_q/\gcd(L_q,K)=p^b,\qquad b\ge1.
\]
Then at first-clock depth \(a<b\), the outputs modulo \(p^a\) and **any** \(q^e\) can be specified independently. At every depth \(a\ge b\), the \(p\)-address determines the single \(q\)-phase. The \(q\)-output remains onto for every regular phase, is pinned modulo \(q\) for a critical phase, and is a translated square image on each nondegenerate critical phase. In particular, if exactly \(u\) of the \(p^b\) available phases are nondegenerate critical and the rest regular, then a fraction \(u/p^b\) of the \(p\)-addresses hit a fold. The limiting coverage fraction in the product of output rings (as \(q\)-depth grows) is \(1-u/p^b+(u/p^b)/(2(q+1))\) for any \(a\ge b\).

**Proof.** On the fixed \(p\)-phase, the regular isometry makes a value modulo \(p^a\) equivalent to exactly one class of the parameter \((k-k_0)/K\) modulo \(p^a\). Thus the relaxed pin \(K\) is replaced by \(Kp^a\), not by a pin on the \(q\)-output. For \(a<b\) the \(q\)-phases are not all frozen, and Hardy's three-phase test finds a regular one within this parameter progression. The progression step needed for that phase remains prime to \(q\), so the resulting \(q\)-adic isometry gives the full image at every depth. For \(a\ge b\) the \(q\)-phase is fixed, and the completion inside that phase is unrestricted at \(q\), again because the new pin has no factor \(q\). Apply the regular or quadratic normal form in that phase. Varying the input \(p\)-address at depth \(a\) sends exactly \(p^{a-b}\) addresses to each \(q\)-phase. A square image at a pinned first digit has limiting fraction \(1/(2(q+1))\), as in the cited fold law. All these finite addresses recur for arbitrarily large nonnegative parameters.

## Two explicit dated failures

In both cases take \(p=13,\ K=12\).

- **Pin \(k=5\bmod12\), choose \(q=313\).** The full tame period at \(q\) is 78. Both clocks are individually onto at all depths, but depth \(b=1\) of the first clock is enough to force a fold. Specifically \(H=3\bmod13\) pins \(k=41\bmod78\), and then necessarily \(H=21\bmod313\). For a direct normalized representative \(k=41+156x\), the square-image center modulo \(313^2\) is 36,642 and the multiplier is \(313\cdot232\); there are 157 residues.
- **Pin \(k=10\bmod12\), choose \(q=677\).** The full tame period is 338. The entire first 13-adic digit remains compatible with any 677-adic depth. The failure starts at the **second** digit: \(H=51\bmod169\) pins \(k=22\bmod338\), and then \(H=221\bmod677\). In the representative \(k=22+2028x\), the center modulo \(677^2\) is 32,717 and the square multiplier is \(677\cdot48\), giving 339 residues.

In each example the displayed critical phase is unique under the initial pin. The fixed slope at 13 is 10 and 2 respectively modulo 13. Neither example constrains other \(+2\) constructions; this is an obstruction to using these two alternating-ladder clocks as independent finite address dials.

## Exact replay

The replay checks the tame periods and all available phases, the complete smaller output address range, the larger-prime square images modulo \(q^2\), and a regular sibling for each bad phase. It evaluates the exact lower endpoint formula 2,162 times.

```js
console.log((()=>{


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



function ord(x,p){let a=x,k=1n;while(a!==1n){a=a*x%p;k++;}return k;}
const gcd=(a,b)=>b?gcd(b,a%b):a, lcm=(a,b)=>a/gcd(a,b)*b;
function assert(ok,msg){if(!ok)throw Error(msg);}
let checks=0,out=[];
for(const [q,k0,critical] of [[313n,5n,41n],[677n,10n,22n]]){
 const K=12n,p=13n,L=lcm(ord(4n,q),ord(9n,q));
 const g=gcd(K,L), pp=L/g,b=pp===13n?1:2;
 assert(pp===p**BigInt(b),"depth");
 const crit=[];
 const DD=v(D,25n,q),FF=v(F,175n,q);
 for(let j=0n;j<pp;j++){
  const r=k0+K*j;
  if(m(-10n+DD*pow(4n,r,q)+FF*pow(9n,r,q),q)===0n)crit.push(r%L);
 }
 assert(crit.length===1&&crit[0]===critical,"critical phases");
 let bad=k0;while((bad-critical)%L)bad+=K;
 const ap=Hscaled(bad,pp),aq=Hscaled(bad,q);
 let previous=new Set(), last=new Set();
 const early=K*pp/p,step=K*pp;
 for(let j=0n;j<q;j++){last.add(Hscaled(bad+step*j,q*q));checks++;}
 assert(last.size===Number((q+1n)/2n),"square fold at depth 2");
 let h0=Hscaled(bad,q*q);
 const q4=(pow(4n,step,q*q)-1n)/q,q9=(pow(9n,step,q*q)-1n)/q;
 const c=m(step*(DD*pow(4n,bad,q)*q4+FF*pow(9n,bad,q)*q9),q);
 const h1=Hscaled(bad+step,q*q);
 const b1=m(h1-h0,q*q)/q-c;
 const center=m(-b1*pow(m(2n*c,q),q-2n,q),q);
 const hc=Hscaled(bad+step*center,q*q);
 for(let j=0n;j<q;j++)assert(last.has(m(hc+q*c*j*j,q*q)),"square image");
 const good=bad+early;
 for(let j=0n;j<q;j++){previous.add(Hscaled(good+step*j,q));checks++;}
 assert(previous.size===Number(q),"regular sibling");
 const pScan=new Set();
 for(let j=0n;j<pp;j++){pScan.add(Hscaled(k0+K*j,pp));checks++;}
 assert(pScan.size===Number(pp),"first clock");
 out.push({q:String(q),K:String(K),k0:String(k0),L:String(L),bad:String(bad),b,ap:String(ap),aq:String(aq),center:String(hc),c:String(c),pairMod24:String(Hscaled(bad,24n)),q2:last.size});
}
return {checks,out};
})());
```
