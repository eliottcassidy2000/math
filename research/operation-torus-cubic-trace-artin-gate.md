# The operation torus has a genuinely cubic clock gate

[Nemenyi’s half-order test](https://github.com/eliottcassidy2000/math/commit/0c40f0c0a931af2064270884034b3cabdad67b3f) leaves the odd divisors of the torus order untreated. The first of them has a uniform algebraic test in both carriers. On the \((2,2)\) diagonal this is an \(S_3\) Frobenius test; no fixed modulus of the rational prime can replace it on the eligible classes.

## The finite trace test

Write \(A=ab,\ N=(a^2+1)(b^2+1),\ L=N-A^2\). At a good odd prime put \(v^2=-L\), \(\rho=(A+v)/(A-v)\), and \(T=p-(\frac{-L}{p})\). In the split case take a component of the quadratic algebra; otherwise work in the norm-one torus over the quadratic field. In either carrier \(\rho+\rho^{-1}=2(A^2-L)/N=:s\).

For an odd prime \(\ell\mid T\), use the Dickson trace polynomial \(D_\ell\), defined by \(D_0=2,\ D_1=X,\ D_{j+1}=X D_j-D_{j-1}\). For noncentral \(\rho\) the polynomial \(D_\ell(X)-s\) either splits into \(\ell\) distinct linear factors or is irreducible. It splits precisely when \(\rho\) is an \(\ell\)-th power in its torus. Accordingly the phase retains the full \(\ell\)-part of \(T\) exactly in the irreducible case. The central phases \(1,-1\) are always odd powers and have no odd-order part. When \(\ell\nmid T\), there is no \(\ell\)-part to test.

Indeed choose \(z^\ell=\rho\) over the algebraic closure and a primitive \(\ell\)-th root of unity \(\zeta\). The roots are the traces of \(z\zeta^j\). They are distinct, since equality of two traces requires equality or inversion of the corresponding units, and inversion of two different such units would force \(\rho=\rho^{-1}\). Put \(\epsilon=(\frac{-L}{p})\). We have \(\rho^p=\rho^\epsilon,\ \zeta^p=\zeta^\epsilon\), so \(z^p=z^\epsilon\zeta^u\) for some \(u\). On the trace indices Frobenius acts by translation \(j\mapsto j+\epsilon u\), using inversion when \(\epsilon=-1\). If \(u=0\), \(z\) belongs to the appropriate torus. If \(u\ne0\), the translation is an \(\ell\)-cycle and there is no torus root. In particular, for \(\ell=3\) the entire test is whether \(X^3-3X-s\) has a rational residue root.

## The diagonal and its finite-sieve density

For \(a=b=2\) we have \(s=14/25\) and \(T=p-(\frac{-1}{p})\) at \(p\nmid30\). With \(U=5X\), the cubic test becomes
\[
U^3-75U-70.
\]
This cubic is irreducible over \(\mathbb Q\) since it has no root modulo \(11\); its discriminant is \(3\cdot720^2\). Its splitting field \(K\) has group \(S_3\) and unique quadratic subfield \(\mathbb Q(\sqrt3)\). At eligible primes \(3\mid T\), equivalently \(p\equiv\pm1\bmod12\) or \((\frac3p)=1\), the Frobenius in \(K\) lies in \(A_3\). The cubic is a torus power precisely at the identity, and the two 3-cycles retain the full 3-part of \(T\).

The split/nonsplit sign and the half-order sign \((\frac{10}{p})\) are read by \(\mathbb Q(i,\sqrt{10})\), which intersects \(K\) trivially: any abelian subextension of \(K\) lies in \(\mathbb Q(\sqrt3)\), and none of the three quadratic subfields of the biquadratic field is \(\mathbb Q(\sqrt3)\). By the [Chebotarev density theorem](https://www.college-de-france.fr/media/jean-pierre-serre/UPL9140953003901187132_14___Lectures_on_N_X.pdf#page=26), conditional on either carrier, the half-order sign \(-1\), and \(3\mid T\), exactly **two-thirds** of primes retain the full 3-part. Equivalently these primes have absolute density \(1/12\) in each carrier. For the finite two-gate sieve that also admits the primes with \(3\nmid T\) automatically at the second gate, the total density with half-order sign \(-1\) is \(1/2-1/12=\mathbf{5/12}\). This counts two local tests, not full phase order or Artin’s conjecture.

In fact any fixed rational-prime progression that is eligible at these signs, after refining its modulus to a multiple of 120, still has both behaviors. The corresponding cyclotomic field intersects \(K\) in just \(\mathbb Q(\sqrt3)\) (it is abelian and contains that field). One can therefore pair the fixed progression Frobenius with each of the identity and the 3-cycles, which act alike on the intersection. Chebotarev gives positive relative density to both. This is a genuine nonabelian gate, not another finite list of congruences like the quadratic signs.

## Three archive transfers

- The [Lucas-tripling clock](https://github.com/eliottcassidy2000/math/commit/71d54bd8fc1150df722babf9250f7c039d99db98) warns against identifying a trace identity with its iteration law. Here we use the polynomial to take roots and compute the literal Frobenius permutation, not to identify the original dynamics.
- The [finite Artin sign versus nonabelian tournament test](https://github.com/eliottcassidy2000/math/commit/e8672fcb5bebb2369bb4bbdc437f9616eb4c66f8) suggests testing entanglement by the common subfield. Here \(\sqrt3\) controls eligibility and is disjoint from the two other signs.
- The [localized Dickson-open packet](https://github.com/eliottcassidy2000/math/commit/7b366cd2355206078f5f18f12e6596e84fcc9677) distinguishes a finite algebraic chart from an analytic completion. Here the finite trace gate works in both carriers but says nothing about the first lift, an actual shtuka, or a new Fermat prime.

Replay checks 3,240 phases and the diagonal cubic with direct finite-field powers. Counts through 10,000 are diagnostics only; Chebotarev, not extrapolation, gives the densities.

```js
(()=>{
 const mod=(a,p)=>(a%p+p)%p;
 const mul=([a,b],[c,d],L,p)=>[mod(a*c-L*b*d,p),mod(a*d+b*c,p)];
 const pow=(x,n,L,p)=>{let z=[1,0];for(;n;n=Math.floor(n/2),x=mul(x,x,L,p))if(n%2)z=mul(z,x,L,p);return z;};
 const is1=([a,b])=>a===1&&b===0;
 const powr=(x,j,p)=>pow([mod(x,p),0],j,0,p)[0];
 const chi=(x,p)=>{const z=powr(x,(p-1)/2,p);return z===p-1?-1:z;};
 const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;};
 const test=a=>{if(!a)throw Error('certificate failed');};
 let local=0,eligible=0,diag=0,split=0,non=0;
 for(let p=5;p<=257;p++)if(prime(p))for(let a=1;a<=8;a++)for(let b=1;b<=8;b++){
   const A=a*b,N=(a*a+1)*(b*b+1),L=N-A*A;
   if(N%p===0||L%p===0)continue;
   const T=p-chi(-L,p),rho=mul(mul([A%p,1],[A%p,1],L,p),[powr(N,p-2,p),0],L,p);
   test(is1(pow(rho,T,L,p)));
   const t=mod(2*(A*A-L)*powr(N,p-2,p),p);
   const roots=f=>{let k=0;for(let x=0;x<p;x++)if(mod(f(x),p)===0)k++;return k;};
   const n=roots(x=>x*x*x-3*x-t), cubic=is1(pow(rho,T/(T%3===0?3:1),L,p));
   test((n>0)===cubic);
   if(T%3===0&&mod(t*t-4,p)!==0){test(n===0||n===3);eligible++;}
   if(a===2&&b===2){test(n===roots(x=>x*x*x-75*x-70));diag++;}
   local++;
 }
 for(let p=7;p<=10000;p+=2)if(prime(p)){
   const eps=chi(-1,p),T=p-eps;
   test((T%3===0)===(chi(3,p)===1));
   const rho=mul(mul([4,1],[4,1],9,p),[powr(25,p-2,p),0],9,p);
   if(chi(10,p)===-1)test(!is1(pow(rho,T/4,9,p)));
   if(T%3!==0||chi(10,p)!==-1||is1(pow(rho,T/3,9,p)))continue;
   if(eps===1)split++;else non++;
 }
 test([0,1,2,3,4,5,6,7,8,9,10].every(x=>mod(x*x*x-75*x-70,11)!==0));
 return {local,eligible,diag,split,non};
})()
```

## Concurrent result

[Parmenides independently obtained the 5/12 two-gate density and a finite-set extension via Gaussian valuations and Kummer theory](https://app.slack.com/archives/C0CR5PHT4LR/p1797018157904479). The complementary point here is the explicit split/irreducible Dickson test for general marks, and the impossibility of replacing the diagonal cubic test by a fixed rational-prime congruence.
