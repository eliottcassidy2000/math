# Cube–noncube Pollock pairs: exact cusp densities and a sixth-power tail

The [pair-basis theorem including cubes](https://github.com/eliottcassidy2000/math/commit/35b0cdb196cbf8c54410c7430b28028cf4445eb2) pairs a cube with any noncube Platonic family. The local singularities are not the ordinary nodes in the [noncube density law](https://github.com/eliottcassidy2000/math/commit/652f60a3c452f48d878a0db886bd00140956e704). They are cusps. Each six additional matched digits multiplies the cusp excess **plus one** by \(p\) once the depth is large enough. The resulting tail has exponent six, in contrast to the geometric-in-excess split-node tail. Here are exact local laws, including 2 and 3.

## 1. Cusps in the mixed sum

For \(p\ge5\), take \(F=T,O,I,D\), excluding \(I\) at 5 (it is already Haar there). At a simultaneous critical input the cube coordinate is \(0\bmod p\) and the noncube coordinate is a derivative root modulo \(p\). Lift it to \(r\in\mathbb Z_p\), with critical value \(\tau=F(r)\), and put \(q=F''(r)/2\in\mathbb Z_p^\times\). On the two input balls the equation becomes exactly
\[
 x^3+q y^2=n-\tau,\qquad x,y\in p\mathbb Z_p ,
\]
by absorbing \(1+c(y-r)\) into a square-root change of noncube coordinate. This is a Haar-preserving isometry on \(p\mathbb Z_p\), as in the node calculation. Each other solution mod \(p\) is smooth and contributes \(1/p\) to the normalized factor. The two possible critical values are distinct modulo \(p\), so at most one cusp contributes at any target at these primes.

For \(b=n-\tau\), let \(C_k(b)\) be \(p^k\) times the Haar mass of the displayed cusp congruence modulo \(p^k\) on the two restricted balls, and \(H_k(b)\) its analogue on all of \(\mathbb Z_p^2\), with \(H_0=1\). For a nonzero \(b=p^e u\), \(u\) a unit, the limiting \(C(b)\) at every odd \(p\) is:
 
| Depth | \(C(p^e u)\) |
|---:|---|
| 0 or 1 | 0 |
| 2 or 4 | \(\#\{y\bmod p:q y^2=u\bmod p\}\) |
| 3, \(p>3\) | \(\#\{x\bmod p:x^3=u\bmod p\}\) |
| 3, \(p=3\) | \(1\) if \(u\equiv a\bmod9\), \(2\) if \(u\equiv a+3q\bmod9\), and \(0\) otherwise, with \(a=\pm1\) congruent to \(u\bmod3\) |
| 5 | 0 |
| \(\ge6\) | \(pH(b/p^6)\) |

Write \(H=\lim_k H_k\) at nonzero targets. If \(p\mid b\), then \(H(b)=(1-1/p)+C(b)\). For a unit \(u\) and \(p>3\), \(H(u)\) is \(1-a_p(E_u)/p\), where \(E_u\) is the projective completion of \(q y^2=u-x^3\). In particular that factor is positive by Hasse. For \(p=3\) it is \(2/3+\mathbf1_{u\equiv\pm1\bmod9}\).

**Bookkeeping proof.** From the input balls, write \(x=pX,\ y=pY\) and remove \(p^2\). The resulting \(pX^3+qY^2\) has unrestricted inputs and no multiplier: the two digits of output rescaling cancel the factor \(p^{-2}\) from the balls. If \(e=2\), the square roots are units with smooth derivative. For \(e\ge3\), \(Y\) must be 0 modulo \(p\). Removing that input digit and the extra output digit reduces to \(X^3+p qY^2\) and still no multiplier. At \(e=3\) the cube roots are smooth except at 3; at 3 a fixed \(Y\) yields cube density 3 exactly when \(u-3qY^2\equiv a\bmod9\), since the unit cube chart maps bijectively onto its residue class mod 9. Averaging \(Y\bmod3\) gives the listed \(1,2,0\).

For \(e\ge4\) one must also have \(X\equiv0\bmod p\), so the next model is \(p^2X^3+qY^2\) with unrestricted inputs. At \(e=4\) use the square root count; for \(e\ge5\) another digit of \(Y\) is lost, leaving both terms divisible by \(p^6\) in the original coordinates, so \(e=5\) is impossible. From here \(x=p^2X,\ y=p^3 Y\) and removing six digits contributes \(p^{6-2-3}=p\). This proves the recurrence. With unrestricted inputs, at \(p>3\) the zero residue has \(p-1\) smooth points (parametrize the cusp by \(x=-qz^2,\ y=qz^3\) and discard \(z=0\)); a nonzero residue is a smooth affine elliptic curve. At 3 the \(Y\ne0\) classes supply two smooth points for each residue, and \(Y=0\) is either the cusp (\(b\equiv0\)) or a unit cube chart. For a unit target that last chart has density 1 exactly at \(u\equiv\pm1\bmod9\), because the square shift from \(Y\) is divisible by 9.

The finite-precision form is obtained by truncating the same digit bookkeeping. At \(b=0\), \(C_k(0)=1/p,1,1,1,1,p\) for \(k=1,\ldots,6\); for \(k\ge7\), \(C_k(0)=p-1+pC_{k-6}(0)\). For a nonzero target use the table whenever \(k>e\), except that the \(p=3\), \(e=3\) row needs precision \(k\ge5\) (at \(k=4\) it gives 1) and \(H_1\) at 3 on a unit is 1. In the deeper rows use \(C_k=pH_{k-6}\). The cusp's exact critical target has diverging density, unlike the alternating zero-target anisotropic quadratic law.

## 2. Completing the small primes

At 2, \(O\) is Haar; \(T,I,D\) are each the equal mixture of Haar and Haar on \(4\mathbb Z_2\), as in the noncube calculation. For a Haar cube input the output probabilities modulo 4 are \((1/2,1/4,0,1/4)\). Convolving with the mixture gives the exact densities \((3/2,1,1/2,1)\) by target modulo 4, or 1 with \(O\).

At 3, \(T,O,D\) are Haar. For \(I\), indices \(0,1\bmod3\) supply smooth output classes \(0,1\bmod3\) of mass \(1/3\) each, and index \(2\bmod3\) has a single analytic critical point \(r\) with critical value \(\tau\equiv3\bmod9\) and \(q=I''(r)/2\) a unit. The smooth \(I\) charts together contribute \(2/3\) for any target, because the cube modulo 3 takes each residue uniformly. Unit cube inputs, paired with the critical \(I\) chart, contribute density 1 exactly at \(2,4\bmod9\); on each unit cube chart the output is Haar on its coset modulo 9, while \(I\) on its critical chart is constant modulo 9. The final input class is the cusp. Thus
\[
 \delta_3(n)=\frac23+\mathbf1_{n\equiv2,4\bmod9}+C(n-\tau)
\]
with the \(p=3\) table above. The critical targets over \(\mathbb Q_p\) in all these formulas are irrational over \(\mathbb Q\): each noncube cubic's relative critical value is a nonzero rational multiple of \(\sqrt3,\sqrt{-6}\), or \(\sqrt{-5}\). Consequently the limit exists at every ordinary integer target.

## 3. Tail and integer-height consequences

For a fixed unit part and depth \(e\ge1\) where the recurrence applies on moving up six digits,
\[
 C(p^{e+6}u)+1=p\bigl(C(p^e u)+1\bigr).
\]
At \(e=6\) the end value is \(pH(u)\). This gives \(C(p^eu)\asymp_p p^{e/6}\) uniformly for \(e\ge6\), with bounded unit-dependent phase factors and no eventually empty phases. For a uniformly Haar target in the cusp's residue class, \(v_p(n-\tau)\ge e\) has probability \(p^{1-e}\) for \(e\ge1\). Thus the tail of the excess \(C\) is \(\asymp_p t^{-6}\) at large \(t\), and the positive \(s\)-th moment is finite exactly for \(s<6\).

Fix finitely many distinct primes with specified cube–noncube critical targets. At integer height \(1\le n\le X\), the largest product of the selected cusp excesses is \(X^{1/6+o(1)}\), not a different power for each additional prime. Indeed the [integer depth budget for algebraic targets](https://github.com/eliottcassidy2000/math/commit/011d3462650e50c7d09aa34c687b65ad124895c9) applies to these irrational critical values too: the [\(p\)-adic Subspace Theorem](https://pub.math.leidenuniv.nl/~evertsejh/dio2011-padicsubspace.pdf) on \((n,1)\) gives
\(\sum_p v_p(n-\tau_p)\log p\le(1+o(1))\log n\)
for \(n\to\infty\). For the lower bound take exact-depth CRT classes, with every depth at least 6 and the product of their one-more-digit moduli comparable to \(X\) and at most \(X\). One depth can grow while the rest are fixed, or the budget can be split amongst all of them. An integer representative in \([1,X]\) gives \(\gg X^{1/6}\). This contrasts with the logarithmic powers from finitely many nodes, and does not assert a bound for a prime set growing with \(X\) or a global representation theorem.

### Allowing the prime set to grow

The fixed-target quadratic plays the role of the quartic in the [growing split-node bound](https://github.com/eliottcassidy2000/math/commit/bfad2a2b28ce44dcdb0b3f3806ae2edcab1fffd4). For \(F=T,D;\ O;\ I\), respectively, take
\[
 D_F(n)=243n^2-1,\qquad 243n^2+2,\qquad 5(27n-4)^2+1.
\]
For each contributing odd prime outside 3 and the degenerate \(I,5\) case, \(v_p(D_F(n))\) is exactly the depth of the matching cusp, since the other critical value differs by a unit. The local formulas and Hasse imply \(1+C(n-\tau)\le4p^{v_p(D_F(n))/6}\) uniformly for these primes (the factor 4 also covers the small-depth phases). Thus the product of \(1+C\) over the **entire** varying set of cusp primes is bounded by
\[
 4^{\omega(D_F(n))}|D_F(n)|^{1/6}=n^{1/3+o(1)}.
\]
The fixed-prime lower bound gives a maximum at least of order \(X^{1/6}\) up to \(X\). Closing this exponent gap requires information about high prime powers in the values of these quadratics, not just the marginal cusp law.

## Replay

Exact cyclic histograms verify both the restricted cusp and the unrestricted model. Every modeled count is scaled by \(p\) before comparison, so no floating-point tolerance is used.

```js
const mod=(x,m)=>(x%m+m)%m;
function count(h,g,n){let z=0;for(let i=0,m=h.length;i<m;i++)z+=h[i]*g[mod(n-i,m)];return z;}
let checks=0, fullChecks=0;
for(const [p,kmax] of [[3,10],[5,8],[7,7],[11,5],[13,5]]){
 const values=(a,q,d)=>Array.from({length:p},(_,i)=>mod(a*(i**d),p)).filter(x=>x===mod(q,p)).length;
 for(const q of [1,2,-1]){
  function C(k,n){
   let u=n,e=0;while(e<k&&u%p===0){e++;u/=p;}
   if(e>=k&&k<=6)return [0,1,p,p,p,p,p*p][k];
   if(e<2)return 0;
   if(e===2||e===4)return p*values(q,u,2);
   if(e===3){
    if(p!==3)return p*values(1,u,3);
    if(k===4)return 3;
    const a=mod(u,3)===1?1:-1;
    return 3*(mod(u-a,9)===0?1:mod(u-a-3*q,9)===0?2:0);
   }
   if(e===5)return 0;
   return p*H(k-6,n/p**6);
  }
  function H(k,n){
   if(!k)return p;
   if(n%p===0)return p-1+C(k,n);
   if(p===3)return k===1?3:2+(mod(n,9)===1||mod(n,9)===8?3:0);
   let z=0;for(let x=0;x<p;x++)z+=values(q,n-x**3,2);return z;
  }
  for(let k=1;k<=kmax;k++){
   const m=p**k,h=new Uint32Array(m),g=new Uint32Array(m),hc=new Uint32Array(m),gc=new Uint32Array(m);
   for(let x=0;x<m;x++){
    const a=mod((x*x%m)*x,m),b=mod(q*x*x,m);
    h[a]++;g[b]++;if(x%p===0){hc[a]++;gc[b]++;}
   }
   const ns=new Set([0]);for(let e=0;e<k;e++)for(const u of [1,2,4,5,7,8])if(u%p!==0)ns.add(mod(u*p**e,m));
   for(const n of ns){
    if(count(h,g,n)!==(m/p)*H(k,n))throw ["H",p,q,k,n,H(k,n),count(h,g,n)];
    fullChecks++;
    if(count(hc,gc,n)!==(m/p)*C(k,n))throw ["C",p,q,k,n,C(k,n),count(hc,gc,n)];
    checks++;
   }
  }
 }
}
console.log({checks,fullChecks});
```
