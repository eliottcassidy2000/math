# Exact terminal prime-power precision for two square reads on one responsive Pell disk

The [cap-84 second-digit audit](https://github.com/eliottcassidy2000/math/blob/fc053428c629a7b50f51a8874898badd27157d62/research/collatz-cap84-five-prime-budget-sharp-at-unbounded-precision.md) distinguishes unit-square phases from zero phases. On a **full responsive disk** there is an exact all-precision replacement for repeated prime-power checks at the two-zero phases.

Let \(p\) be odd. On a marked exponent class suppose the *same* scalar coordinate \(T\) fills a disk \(T_0+p^s\mathbb Z_p\), \(s\ge1\). The two endpoints are \(a(T-r_1)\) and \(b(T-r_2)\), for \(a,b\in\mathbb Z_p^\times\). Assume both roots belong to that disk. Write \(h=v_p(r_2-r_1)\).

- If \(h\) is even and finite, the two square conditions are compatible.
- If \(h\) is odd, the two are compatible **exactly** when \(a/b\) is square modulo \(p\) and there is an even integer in \([s,h)\).
- If \(h=\infty\), square slope ratio gives an open set of solutions. For nonsquare slope ratio the only p-adic solution is the common zero; no finite modulus rejects it. Whether one ordinary integer exponent realizes that exact zero is a separate condition.

In the incompatible cases with finite h, the **first rejecting modulus is precisely \(p^{h+1}\)**. This gives a real distinction from just going to the second digit: if the roots first separate at depth 3 and the slope classes oppose, the phase passes p² and p³ but fails at p⁴. If a phase already gives both unit squares, this result does not change its unlimited-precision survival.

## Proof

Translate the first root to zero, so \(t=T-r_1\in p^s\mathbb Z_p\), and set \(d=r_2-r_1\). If \(v_p(t)<h\), both differences have that valuation and the same leading digit. The two square demands are therefore equivalent to an even valuation in \([s,h)\) and equal slope square classes. Choose a matching leading digit and both then lift with no further condition.

For odd \(h\), \(v_p(t)\ge h\) forces at least one of \(t,t-d\) to have the odd valuation h, making it a nonsquare after either multiplication by a unit. For even h, write \(t=p^h u\) and \(d=p^h\delta\). The residue-field conic \(y^2/a-z^2/b=\delta\) has a point: the two sets of residues being compared are translates and rescalings of the squares, each of size \((p+1)/2\). It is nonsingular at every point because \(\delta\) is nonzero, so lift one variable and obtain a value of u in the prescribed disk. For the finite obstruction, setting \(t=0\) passes all moduli through \(p^h\), but the odd valuation obstruction is already visible at \(p^{h+1}\). If the roots are equal, take their common value; off it the two nonzero values have constant ratio.

For the unit-gate version of the **same Pell orbit**, write its stride as \(1+p^k(A+B\sqrt D)\), with \(k\ge1\), \(B\) a unit, \(p\nmid DXY\), and norm one. Then the successive \(X^2\) reads differ with valuation exactly \(k+v_p(j-i)\), by the first nonzero binomial term and the norm constraint \(A=0\bmod p\). Thus the coordinate fills its disk at every precision. In a critical phase where this derivative is not a unit, one must prove the actual image before applying the criterion. No claim is made that every formal phase in the cap-84 atlas meets these hypotheses.

```js
function trial(p,s,r,a,b,u){
 const q=p**u,space=new Uint8Array(q),P=p**s,d=r===null?0:p**r;
 for(let x=0;x<q;x++)space[x*x%q]=1;
 for(let t=0;t<q;t+=P)if(space[(a*t%q+q)%q]&&space[(b*(t-d)%q+q)%q])return true;
 return false;
}
for(const p of [3,5,7,11])for(let s=1;s<=3;s++)for(let r=s;r<=4;r++)for(const a of [1,2])for(const b of [1,2]){
 let square=false;for(let t=0;t<p;t++)if((b*t*t-a)%p===0)square=true;
 const prediction=r%2===0||(s+(s%2)<r&&square);
 if(trial(p,s,r,a,b,r+1)!==prediction||!trial(p,s,r,a,b,r))throw Error("local cut");
}
```

The result is a local square-by-square test, not an integer-square or Collatz descent certificate. It gives the last meaningful digit once the original phase has been kept.
