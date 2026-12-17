# Exact axis exchange and stationary tails in the Mondrian ladder

The [marked-layer law](https://github.com/eliottcassidy2000/math/blob/8877d659841ad1b9a51995456dca54388ec0f925/research/mondrian-square-ladder-marked-valuation-at-the-optimal-layer.md) finds asymptotically fair horizontal and vertical states. Their fairness is in fact exact, at every depth, after conditioning on any valuation and on any layer. The tie mass itself need not be independent or asymptotic.

Fix an odd prime \(p\) and \(p^J<n<p^{J+1}\). Let \(m=n\) for \(n\) odd, \(m=n-1\) otherwise. Define \(B(n)\) as the number of odd quotients \(\lfloor m/p^i\rfloor\) for \(1\le i\le J\), and \(V=v_p(n)\), capped at \(J\) for the periodic-tail model as in the source. The two axis exponents are \(B,\ J+V-B\).

## 1. Literal reflection

Define \(R(n)=C-n\) for \(C=p^J+p^{J+1}\). This permutes the open block, preserves the parity of \(n\), and preserves the capped valuation \(V\) since \(p^J\mid C\). For \(i\le V\), both indicated floor quotients are odd: when \(n\) is odd its quotient by the odd divisor \(p^i\) is odd, and when \(n\) is even, \(\lfloor(n-1)/p^i\rfloor=n/p^i-1\) is odd. For \(i>V\), the two floor quotients sum to \(C/p^i-1\), an odd integer, regardless of the parity of \(n\). Indeed for odd \(n\) they are the two usual complementary floors of \(n/p^i,(C-n)/p^i\); for even \(n\) lowering each numerator by one changes neither floor, since neither is divisible by \(p^i\). Thus exactly one is odd at each of these positions. We get
\[
 V(R(n))=V(n),\qquad B(R(n))=J+V(n)-B(n).
\]
So \(R\) preserves the maximum \(E\) and exchanges the two axes. In every finite cell \((E,V)\), horizontal-bound and vertical-bound cases are equally numerous, not just equally likely in the limit. Midpoint or same-axis ties are not paired with non-ties.

## 2. Exact stationary path law after the marked prefix

For the uniform full block \([p^J,p^{J+1})\), on \(V\ge k\) the \(k\) initial parity states are plus and the remaining signs start from a plus state with transition stay \(a=(1+1/p)/2\), flip \(b=(1-1/p)/2\). The subset \(V\ge k+1\) has relative mass \(1/p\) and pins the first of those remaining signs to plus, leaving subsequent transitions unchanged. At \(V=k<J\) subtract \(1/p\) from the plus mass \(a\), leaving \(b\) on each sign. The remaining \(J-k\) signs therefore form the *stationary symmetric* two-state chain exactly. Removing the artificial initial endpoint of the block only changes \(V=J\), where the capped statistic is a tie anyway.

In particular at \(V=k\), the signed axis difference is a sum of \(s=J-k\) stationary signs, with zero mean and exact variance \(s+2\sum_{j=1}^{s-1}(s-j)p^{-j}\). This gives full symmetry, not just equal probabilities at low slack; it explains why the valuation tail can pin signs without biasing the selected axis. All of these claims concern the local exponents of the given square ladder, not global optimality across other tilings.

A limitation relevant to gluing: this particular reflection mechanism cannot be used at two positive-depth primes on the same nonempty intersection of prime blocks. A common reflection constant of this type would have midpoint a multiple of both prime powers, hence at least their product. For the smaller prime, that product is already beyond its block's upper endpoint. This does not rule out a more subtle joint symmetry.

Archive draws: [parity transplant under reflection](https://github.com/eliottcassidy2000/math/commit/028d0bcc9b6925b0c74e2cb28c17933b834fec41), [Zeckendorf and signed Collatz observer](https://github.com/eliottcassidy2000/math/commit/f106150cee7b6ab2cf1d7703358bda9f2b8777f5), [four-sphere monodromy and paired seams](https://github.com/eliottcassidy2000/math/commit/17415cf2cb5b7addfa064ceb5192f15b892c47f6). The common move is to reflect the full read, not only its folded statistic.

```js
for (const [p,J] of [[3,7],[7,5],[29,3],[31,3]]){
 const lo=p**J,hi=p**(J+1);
 function stat(n){const m=n-n%2+((n%2)?1:-1);let k=0,b=0;for(let q=n;k<J&&q%p===0;q/=p)k++;for(let d=p,i=1;i<=J;i++,d*=p)b+=Math.floor(m/d)%2;return [k,b];}
 for(let n=lo+1;n<hi;n++){let [k,b]=stat(n),[kk,c]=stat(lo+hi-n);if(k!==kk||b+c!==J+k)throw Error([p,J,n,k,b,kk,c]);}
}
```
