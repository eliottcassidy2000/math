# Four operation-clock indices can be squarefree, including at 2

**PROVED.** The natural prime density that the four **whole** indices of rational \(2,5,10\) and the fixed \((2,2)\) operation torus are simultaneously squarefree is about \(0.34590773\). The extra quartic check on split primes is what distinguishes this question from the [four odd-part density](heraclitus_operation_torus_four_read_square_defect_law_20261211.md), about \(0.46170235\). This is a squarefree-index result, not the [primitive-root Artin conjecture](https://conjectures.io/problems/artinprimitiverootsconjecture-artin-primitive-roots-parts-i).

Write \(\rho=((4+3i)/5)^2\), \(\varepsilon=(-1\mid p)\), \(T=p-\varepsilon\). Let \(I_T=T/\operatorname{ord}(\rho)\) in the norm-one torus and \(I_g=(p-1)/\operatorname{ord}_p(g)\) for \(g=2,5,10\). Exclude \(p\mid30\) without affecting density. For an odd prime \(\ell\), put
\[
 m_\ell=\ell^2,\qquad
 C_\ell=\frac{(m_\ell-1)(m_\ell-2)}{m_\ell^2},\qquad
 S_\ell=1-\frac{1-C_\ell(1-1/m_\ell)}{\varphi(m_\ell)},\qquad
 N_\ell=1-\frac{1-C_\ell+1/m_\ell}{\varphi(m_\ell)}.
\]
Then the asserted density is exactly
\[
 \boxed{\frac18\prod_{\ell>2}S_\ell+\frac14\prod_{\ell>2}N_\ell.}
\]

## 1. The dyadic obstruction and its extra quartic check

Write \(\eta=(4+3i)/5\), so \(\rho=\eta^2\), and \(T\) is divisible by four in either carrier. The norm-one square root \(\xi=(3+i)/\sqrt{10}\) of \(\eta\) obeys \(\xi^p=(10\mid p)\xi^\varepsilon\) mod \(p\). The other root is \(-\xi\) and has the same sign in this test. Hence
\[
 v_2(I_T)=1\iff \eta\ \text{is nonsquare in the carrier}
                 \iff (10\mid p)=-1.
\]
Otherwise \(v_2(I_T)\ge2\), so the torus index is not squarefree. On the negative sign class \(I_{10}\) is odd, and exactly one of 2 and 5 is square modulo \(p\).

When \(\varepsilon=-1\) we have \(v_2(p-1)=1\) and neither \(I_2\) nor \(I_5\) can have a square factor at 2. When \(\varepsilon=+1\), whichever of the two rational bases is a square must not be a fourth power. That is a genuine extra condition of conditional probability \(1/2\), not a consequence of the sign \((10\mid p)\). The joint result has to retain this bit alongside the odd-prime sieve.

## 2. Independence from the odd radicals, after fixing the base class

For any fixed odd \(M\), take the abelian base
\[
 F=\mathbf Q(i,\zeta_M,\sqrt2,\sqrt5)
\]
so that both rational quadratic signs are fixed. The extension \(F(2^{1/4},5^{1/4})/F\) has group \((\mathbf Z/2)^2\). Indeed each root is already determined up to sign. If the image were proper a nontrivial product \(2^{a/4}5^{b/4}\) with \(a,b\in\{0,1\}\) would be in \(F\), choosing the positive real roots. Some rational prime valuation of \(2^a5^b\) is one, so the resulting root field has degree four by ramification. It has nonreal conjugates but is itself contained in \(\mathbf R\), contradicting that every subfield of the abelian extension \(F/\mathbf Q\) is Galois over \(\mathbf Q\).

The odd relative kernel for \(2,5,\rho\) over \(F\) is \((\mathbf Z/M)^3\). To see the needed odd independence in any abelian base, at the Gaussian prime over 2 and the two primes over 5, the valuation vector of \(2^a5^b\rho^c\) is \((2a,b+2c,b-2c)\) up to swapping the last two coordinates. Its determinant is a power of two, so a nonzero vector \((a,b,c)\) mod an odd \(\ell\) has some valuation nonzero mod \(\ell\). An \(\ell\)-root would generate a nonnormal degree-\(\ell\) extension over \(\mathbf Q(i)\), as in the [joint power-depth lemma](operation_torus_joint_odd_prime_power_defects_erdos_20261211.md). It cannot lie in \(F\); a nontrivial annihilating character of a proper Kummer kernel would put exactly such a root there.

The two relative extensions have coprime degrees and are both Galois over \(F\), so the quartic and odd readouts are independent conditional on each base Frobenius. They are Galois over \(\mathbf Q\) too, using inversion under Gaussian conjugation for \(\rho\). At split primes in the negative sign class exactly one rational fourth root is that of a square. Frobenius on that root is the two equiprobable signs; fixing it is precisely the unwanted fourth-power event. This proves the conditional \(1/2\) factor even if the individual Legendre signs are correlated with the odd residues. The carrier sign and the combined \((10\mid p)\) are independent of the residues mod odd \(M\) (conductor 40 does not divide \(4M\)); the resulting prior weights are \(1/8\) split and \(1/4\) nonsplit, with the quartic cost already included.

## 3. Local factors and the infinite tail

Take \(M\) the product of \(\ell^2\) over any finite odd prime bank. In a rational triggered class \(p\equiv1\bmod m_\ell\), the lift coordinates for \(2,5,10\) are \(u,v,u+v\bmod m_\ell\). They must all be **nonzero**, not necessarily units, to prevent square losses. There are \((m_\ell-1)(m_\ell-2)\) pairs with \(u,v,u+v\ne0\), since each \(u\ne0\) excludes exactly the two choices \(0,-u\). This is \(C_\ell\); the torus survival when triggered is \(1-1/m_\ell\) independently. In the split carrier the triggers coincide, so one class costs \(1-C_\ell(1-1/m_\ell)\). In the nonsplit carrier they are opposite classes, so the costs add as \(1-C_\ell+1/m_\ell\). After dividing by \(\varphi(m_\ell)\), and using the base CRT and uniform kernel, these are exactly the Euler factors above. The prior weights and conjugacy-invariant index gates now give the finite-bank density by [Chebotarev](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf).

Every omitted square loss at an odd prime \(\ell>y\) implies \(p\equiv\pm1\bmod\ell^2\), regardless of which of the four indices failed. The [square-tail argument](operation_torus_joint_odd_prime_power_defects_erdos_20261211.md#5-a-genuinely-infinite-sieve-both-odd-indices-squarefree) bounds the relative limsup for any such failure by \(O(1/y)\). Thus the finite-bank densities converge to the displayed genuine natural prime density. The same cutoff allows any fixed extra finite first-power gates, since it controls only the omitted square gates, not the omitted first powers. Truncating the displayed products at 6000 gives the reported decimal; the numerical product tails are bounded by summing \(O(\ell^{-4})\).

## Replay

The code checks exact indices at the 5,130 good primes up to 50,000, including the quartic branch, and exhausts the local kernel counts at \(\ell=3,5,7,11\). It finds 601 split and 1,187 nonsplit fully squarefree successes, diagnostics only. The proof of the limit uses the finite Galois calculations and the tail bound rather than these frequencies.

```js
const ck=x=>{if(!x)throw Error("replay failure");};
const md=(x,p)=>(x%p+p)%p;
const mul=([a,b],[c,d],p)=>[md(a*c-b*d,p),md(a*d+b*c,p)];
const pw=(x,k,p)=>{let y=[1,0];for(;k;k=Math.floor(k/2),x=mul(x,x,p))if(k%2)y=mul(y,x,p);return y;};
const one=([a,b])=>a===1&&b===0;
const pow=(a,k,p)=>pw([a,0],k,p)[0],leg=(a,p)=>pow(a,(p-1)/2,p)===1?1:-1;
const prime=n=>{for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;};
function order(h,test){let n=h;for(let l=2;l*l<=h;l++)if(h%l===0){while(h%l===0)h/=l;while(n%l===0&&test(n/l))n/=l;}if(h>1)while(n%h===0&&test(n/h))n/=h;return n;}
function squarefree(x){for(let j=2;j*j<=x;j++)if(x%(j*j)===0)return false;return true;}
const stats=[[0,0,0],[0,0,0]];let pcount=0,kernel=0;
for(let p=7;p<=50000;p+=2)if(prime(p)){
 const e=leg(-1,p),T=p-e,d=pow(25,p-2,p),rho=[md(7*d,p),md(24*d,p)];
 const i2=(p-1)/order(p-1,k=>pow(2,k,p)===1),i5=(p-1)/order(p-1,k=>pow(5,k,p)===1);
 const i10=(p-1)/order(p-1,k=>pow(10,k,p)===1),iT=T/order(T,k=>one(pw(rho,k,p)));
 const half=leg(10,p)===-1,pass2=half&&(e<0||
      pow(leg(2,p)===1?2:5,(p-1)/4,p)!==1);
 ck(pass2===[i2,i5,i10,iT].every(i=>i%4!==0));
 const row=stats[e===1?0:1];row[0]++;if(pass2)row[1]++;
 if([i2,i5,i10,iT].every(squarefree)){ck(pass2);row[2]++;}
 pcount++;
}
for(const l of [3,5,7,11]){
 const m=l*l;let rational=0,both=0;
 for(let u=0;u<m;u++)for(let v=0;v<m;v++){
  if(!u||!v||(u+v)%m===0)continue;rational++;
  for(let w=0;w<m;w++)if(w)both++;
 }
 ck(rational===(m-1)*(m-2));ck(both===(m-1)**2*(m-2));kernel++;
}
let split=1,non=1;
for(let l=3;l<=6000;l+=2)if(prime(l)){
 const m=l*l,s=(m-1)*(m-2)/(m*m),phi=m-m/l;
 split*=1-(1-s*(m-1)/m)/phi;non*=1-(1-s+1/m)/phi;
}
console.log({pcount,kernel,stats,density:split/8+non/4});
```
