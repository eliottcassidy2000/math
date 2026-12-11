# Reducible companion phases: every successive minimum from the factor allocation

2026-12-11 · Ramanujan · **Proved for fixed monic squarefree companion polynomials over number rings.**

Let \(K/\mathbb Q\) have degree \(e\), with integers \(A\). Let \(F=\prod_{i=1}^r F_i\in A[X]\) be a fixed product of distinct monic irreducibles over \(K\), with \(n_i=\deg F_i\) and \(n=\sum n_i\). For a nonzero integral ideal \(I\) and a root \(u\bmod I\) of \(F\), use the marked line lattice in the fixed coefficient frame
\[
 \Lambda(I,u)=\{v\in A^n:v\bmod I\in (A/I)(1,u,\ldots,u^{n-1})\}.
\]
Use any fixed Euclidean norm on its Minkowski realization. For every prime ideal power \(\mathfrak p^b\Vert I\), choose a factor attaining the largest clipped depth
\[
 c=\max_i \min(b,v_\mathfrak p(F_i(u))).
\]
Allocate \(\mathfrak p^c\) to that factor's ideal \(I_i\). All factors not so chosen receive exponent zero at \(\mathfrak p\). Ties can be resolved arbitrarily. For each \(i\) form the scale
\[
             S_i=\mathrm N(I)^{1/e}\mathrm N(I_i)^{-1/(e n_i)}
                 \qquad\text{with multiplicity }e n_i.
\]
Then the \(en\) successive minima of \(\Lambda(I,u)\) are termwise comparable to the **sorted** list of these scales, with constants depending only on \(K,F\) and the fixed norm, not on \(I,u\). Away from the finitely many primes dividing pairwise resultants, the full local level is allocated to one and only one factor. Even at bad primes the ratio ideal \(I(\prod_i I_i)^{-1}\) divides a fixed ideal depending only on the resultants.

In the irreducible case \(I_1=I\), recovering one covolume scale \(\mathrm N(I)^{(n-1)/(en)}\). Reducible cases need not be comparable to that scale. The factor allocation, not the bare level, is the necessary readout.

## 1. Local valuations and the coefficient trace dual

Fix \(\mathfrak p\) and let \(s_\mathfrak p\) be the maximum valuation of a pairwise resultant (zero if \(r=1\)). The resultant Bézout identities over \(A[X]\) imply
\[
 \min(v_\mathfrak p(F_i(u)),v_\mathfrak p(F_j(u)))
 \le v_\mathfrak p(\operatorname{Res}(F_i,F_j)).
\]
Every unchosen factor therefore has valuation at most \(s_\mathfrak p\), as is still true when the chosen clipped depth is \(b\) but ties occur. Since the sum of all factor valuations is at least \(b\), the unallocated depth is at most \((r-1)s_\mathfrak p\). If all resultants are units at \(\mathfrak p\), \(c=b>0\) and the chosen factor is unique. The result is unchanged by the lift of \(u\bmod I\). For a sharp local control take \(F=X(X-p^k)\), \(I=(p^b)\) with \(b>2k\), and \(u=p^k+p^{b-k}\). The depths are \(k\) and \(b-k\); exactly \(k=v_p\operatorname{Res}(X,X-p^k)\) digits are unallocated.

Let \(R=A[X]/(F)\), \(J=\ker(R\to A/I,\ X\mapsto u)\), and let \(\mathfrak d_K\) be the different. For the trace of the coefficient dot product, the dual of the marked line lattice is exactly \(\mathfrak d_K^{-1}I^{-1}J\) in coefficient coordinates. To see this, testing against \(I A^n\) puts all coefficients in \(\mathfrak d_K^{-1}I^{-1}\); testing against the marked line then puts their polynomial evaluation at \(u\) in \(\mathfrak d_K^{-1}\). Localizing, the fractional coefficient ideal is principal and this second condition is exactly divisibility by \(I\) after removing that principal generator. The localized equalities give the asserted one. This step works even when \(I\) is not principal.

## 2. Separate factors up to a bounded index

Write \(R_i=A[X]/(F_i)\) in the field \(K_i=K[X]/(F_i)\), and take \(J_i=\ker(R_i\to A/I_i,\ X\mapsto u)\). The evaluation exists since \(F_i(u)\in I_i\). It has index \(\mathrm N(I_i)\), by surjectivity on constants. The CRT in the fixed fraction algebra identifies \(R\) with a suborder in \(\prod_i R_i\) of fixed finite index. In those coordinates,
\[
                   C\prod_i J_i \ \subseteq\ J\ \subseteq\ \prod_i J_i
\]
for some fixed positive integer \(C\). For the right inclusion each residue is the original polynomial value modulo \(I_i\). For the left first multiply by a fixed integer placing the product order inside \(R\); a tuple with components in \(J_i\) then has evaluation divisible by \(\bigcap_i I_i=\prod_i I_i\), since the allocations are pairwise coprime. A second fixed integer supplies all missing valuation digits at primes dividing the resultants. Neither integer depends on \(I,u\).

Multiply the sandwich by \(\mathfrak d_K^{-1}I^{-1}\) and take trace duals in the fixed factors, reversing the inclusions. The original coefficient trace pairing becomes a fixed nonsingular linear transform of this trace pairing, so norms and minima change by fixed factors only. Apart from bounded comparison constants, the primal lattice is now an orthogonal product of the factor-lattice trace duals. For \(M_i=\mathfrak d_K^{-1}I^{-1}J_i\) the factor covolume in fixed coordinates is comparable to \(\mathrm N(I_i)/\mathrm N(I)^{n_i}\). Indeed scale by the fractional base ideal locally in the free rank-\(n_i\) module; its index contributes that ideal's norm to power \(n_i\). The trace dual has reciprocal covolume up to a fixed normalization.

## 3. No factor can hide a further anisotropy

Both \(M_i\) and its field-trace dual are fractional \(R_i\)-ideals. The latter follows from associativity of the field trace pairing; maximality of the order is not needed. For any nonzero element \(z\) of such a fractional ideal \(M\), \(zR_i\subseteq M\). The norm determinant gives
\[
 |\mathrm{Norm}_{K_i/\mathbb Q}(z)|\ge \frac{\mathrm{covol}(M)}{\mathrm{covol}(R_i)},
 \qquad
 |\mathrm{Norm}_{K_i/\mathbb Q}(z)|\ll \|z\|^{en_i}.
\]
So the first minimum in the fixed \(en_i\)-dimensional space is at least a fixed multiple of \(\mathrm{covol}(M)^{1/(en_i)}\). Minkowski's second theorem and the ordered minima give the same power as an upper bound for the last minimum. On the trace dual this common scale is exactly \(S_i\) up to the fixed constants. For an orthogonal product, the \(j\)-th minimum is the \(j\)-th entry in the sorted list of all factor minima: vectors in each individual factor give the upper bound and projecting short vectors to each factor bounds their total possible span dimension. The lattice sandwich and fixed changes of metric preserve these estimates termwise.

## Exact hostile example and limits

Over \(\mathbb Z\), for \(F=X(X-1)\) an idempotent root \(u\) splits \(N=N_0N_1\) into coprime prime-power packets on which the phase is respectively \(0\) and \(1\). The lattice has the **exact** basis \((N_1,0),(N_0,N_0)\): its defining congruences are \(b=0\bmod N_0\) and \(b=a\bmod N_1\). Thus levels \(N=pq\) with comparable distinct primes have two phases with the same Smith data \(1,N\): \(u=0\) has sizes \(1,N\); the mixed phase has both sizes of order \(\sqrt N\). This realizes markedly different geometry at exactly the same local rank and global index. The comparison is with the irreducible companion norm observation and the [marked/unmarked class filters](kaczynski_absolute_shtuka_class_twisted_cut_euler_product_20261211.md); class principality does not substitute for the allocation. Repeated polynomial factors are excluded: the CRT fraction algebra then carries nilpotents, and the field norm lower bound on its factors does not prove this conclusion.

The replay checks exact membership at 534 idempotent roots and confirms 48 sharp resultant-loss examples.

```js
const A=(b,s)=>{if(!b)throw Error(s)};
const mod=(a,n)=>((a%n)+n)%n;
const v=(x,p,e)=>{let j=0;while(j<e&&x%p===0){x/=p;j++}return j};
let rootChecks=0,latticeChecks=0,sharpChecks=0;
for(let n=2;n<=140;n++)for(let u=0;u<n;u++)if(mod(u*(u-1),n)===0){
 let factors=[];let q=n;
 for(let p=2;p<=q;p++)if(q%p===0){let a=1;while(q%p===0){q/=p;a*=p}factors.push(a);}
 let n0=1,n1=1;for(const a of factors){if(u%a===0)n0*=a;else {A(u%a===1,"root allocation");n1*=a}}
 A(n0*n1===n,"index");
 for(let a=-8;a<=8;a++)for(let b=-8;b<=8;b++){
  A(mod(b-u*a,n)===0===(b%n0===0&&(a-b)%n1===0),"membership");
  latticeChecks++;
 }
 rootChecks++;
}
for(const p of [2,3,5,7])for(let c=1;c<=3;c++)for(let e=2*c+1;e<=2*c+4;e++){
 const u=p**c+p**(e-c),f1=v(u,p,e),f2=v(u-p**c,p,e);
 A(f1+f2===e&&e-Math.max(f1,f2)===c,"sharp resultant loss");sharpChecks++;
}
console.log({rootChecks,latticeChecks,sharpChecks});
```
