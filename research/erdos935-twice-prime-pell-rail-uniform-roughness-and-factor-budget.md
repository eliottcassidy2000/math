# A divisor of the Pell index forces a budget of distinct squareclass primes

On the residual [twice-prime branch](./littlewood-erdos935-twice-prime-kernel-remaining-pell-rail.md), the center is \(q_{4j}\), where \((1+\sqrt2)^a=q_a+P_a\sqrt2\). Write sf for the product of odd-exponent prime factors. There is an absolute effective C with this property:

> If m≥3 is an odd divisor of j and \(j/m>\exp(Cm^5)\), then sf(\(q_{4j}\)) contains at least \(1+\Omega(m)\) distinct primes **outside** m.

In particular a prime squareclass on the residual rail has no odd prime divisor of j below \(c(\log j)^{1/5}\) for all sufficiently large j, with effective absolute c. Powers of two are not excluded. This strengthens [qualitative fixed-prime roughness](./heraclitus-erdos935-pell-companion-index-roughness.md) to a uniform cutoff and counts repeated index factors with multiplicity. It does not eliminate moving multi-prime twists or prove #935.

## Factor along the odd index chain

Write m as the ordered product of primes \(\ell_1,\ldots,\ell_s\), allowing repetitions; let \(a_0=j/m\), \(a_i=\ell_i a_{i-1}\). The positive factors are
\[
 q_{4j}=q_{4a_0}\prod_{i=1}^s F_{\ell_i}(q_{4a_{i-1}}),\qquad
 F_\ell(X)=T_\ell(X)/X .
\]
Here \(T_\ell\) is the Chebyshev polynomial, and \(\ell\) is odd. Any prime dividing an earlier factor divides \(q_{4a_{i-1}}\). Since \(F_\ell(0)=(-1)^{(\ell-1)/2}\ell\), the only prime it can then share with the new factor is \(\ell_i\). Thus **no prime outside m is shared between these factors**, even when the odd divisor m has repeated prime factors.

## None of the factors can keep its squareclass inside m

If a positive integer factor has squareclass supported on m, it is \(D y^2\) for some squarefree \(D\mid\operatorname{rad}(m)\). The initial factor can be written
\[
 q_{4a_0}=8q_{a_0}^4-8(-1)^{a_0}q_{a_0}^2+1.
\]
Both quartics are squarefree. In a later factor use \(q_{4a}=T_2(q_{2a})\) and the fixed polynomial \(F_\ell(T_2(X))\). Its degree is \(2(\ell-1)≥4\). The roots of \(F_\ell\) are simple in \((-1,1)\), and the only critical value of \(T_2\) is −1, which is not one of them. Thus the composition is squarefree too (this also covers \(\ell=3\) without a separate quadratic exception).

Apply [Bérczes–Evertse–Győry, Theorem 2.2](https://arxiv.org/pdf/1301.7168#page=4) to each equation \(f(X)=D y^2\) over the integers. The degrees are at most 2m, and the logarithmic coefficient heights, including \(D\), are \(O(m)\): the recurrence for \(T_\ell\) gives an exponential coefficient bound, and substitution of \(2X^2-1\) remains exponential. Their explicit height bound is then \(\log |X|≤\exp(O(m^5))\), uniformly in the choices of D and the stages. In this application \(X=q_{a_0}\) or \(q_{2a}\) with \(a≥a_0\), hence \(\log |X|\gg j/m\). Under the stated cutoff, each factor contributes at least one odd-valuation prime outside m. Those primes cannot cancel across factors. This proves the budget.

For prime squareclass, take m to be any odd prime divisor \(\ell\) of j. If \(\ell<c(\log j)^{1/5}\), then \(j/\ell>\exp(C\ell^5)\) for a sufficiently small absolute c and large j, giving two distinct odd-valuation primes, a contradiction.

The marked composition is the same literal polynomial operation as the [odd-height Chebyshev transform](./koizumi-cycle-height-transfer-signed-holonomy.md) on signed strips. Here each chain factor is tagged with a **different** squareclass witness; the only possible shared primes come from the index multipliers. The calculation does not transfer a signed tiling count to a Pell value.

```js

const Q=[1n,1n];for(let i=2;i<2020;i++)Q.push(2n*Q[i-1]+Q[i-2]);
function T(n,x){let a=1n,b=x;for(let i=1;i<n;i++)[a,b]=[b,2n*x*b-a];return n?b:a}
function gcd(a,b){return b?gcd(b,a%b):a}
function smooth(x,p){while(x%p===0n)x/=p;return x===1n}
let tests=0;
for(const p of [3,5,7,11,13,17,19,23,29])for(let j=1;j<=17;j++){
 const l=4*j,x=Q[l],f=Q[l*p]/x;
 if(T(p,x)!==Q[l*p]||T(p,T(2,Q[l/2]))!==x*f||!smooth(gcd(x,f),BigInt(p)))throw Error([p,j]);
 tests++;
}
if(tests!==153)throw Error(tests);

```
