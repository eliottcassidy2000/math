# Nearby prime clocks lock on incomplete Mondrian sampling windows

The marked parity words have [an exact product law on a complete CRT period](https://github.com/eliottcassidy2000/math/blob/0109ded932f54278830cf89589af4727006a3e30/research/mondrian-square-ladder-joint-crt-parity-clock.md). On actual stage windows the product approximation can fail even in two bits, with both one-bit marginals asymptotically fair. In depth two it can fail in the **actual two scale exponents**, not only in a hidden parity mark.

## The local covariance law

Fix depth J≥2 and positive integer h. Set q=p+h and consider stage counts n with n/p^J in a bounded interval I=[u,v) of positive length inside (1,2). Put m=n for odd n and m=n−1 for even n. For the penultimate signs let

    X=(-1)^floor(m/p^(J−1)),   Y=(-1)^floor(m/q^(J−1)).

For fixed J,h, uniformly in such intervals,

    mean(XY) = (1/|I|) integral_I C((J−1) h x) dx
               + O_(J,h)( 1/p + 1/(p|I|) ),
    C(t) = 1 − 2 dist(t, 2Z).

Both means are O_(J,h)(1/(p|I|)). The same claims hold when p and q are primes and counts divisible by either are omitted, by changing the error only. The estimate is an arithmetic clock identity; no assertion of infinitely many primes separated by h is needed.

**Proof.** In scaled coordinate x=m/p^J, the two real floor arguments are px and px−α_p x, where α_p=p[1−(1+h/p)^(-(J−1))]=(J−1)h+O_(J,h)(1/p). The integral over a period of the product of a two-period square wave with its translate by t is C(t); the disagreement occupies a fraction dist(t,2Z). Cut I into complete cells of length 2/p and two end pieces. Inside a complete cell freeze α_p x at its left end: since the true shift varies by O_(J,h)(1/p), the second square wave can differ from the frozen translate only when its argument is within O_(J,h)(1/p) of an integer. This occupies an O_(J,h)(1/p) fraction of the cell. Apply the same bound to the variation in the Lipschitz C and to replacing α_p by (J−1)h. The end pieces cost O(1/(p|I|)). Each product or one-bit observable has O(p|I|+1) jumps, so replacing integration by the equally spaced odd m grid, with two adjacent n per m away from the endpoints, costs O(p^(1−J)+1/(p^J |I|)). The one-bit averages follow by integrating square waves across complete periods directly. In the prime case the removed multiples have relative density O(1/p+1/(p^J |I|)), which does not change the estimate.

## Actual exponents at depth two

Take J=2, q=p+2, and I=[11/8,13/8). In that fixed window the integral average is −3/4. On the unit-count restriction n coprime to pq, both top floor signs are odd for all sufficiently large p because both leading quotients equal one. Thus the [stage denominator formula](https://github.com/eliottcassidy2000/math/blob/86b885fc951db3f3d24b1081f48cb1ec3781d1e9/research/mondrian-square-strip-ladder-minimum-normalized-side.md) makes each exponent equal to **one plus the low floor's parity bit**. The same covariance therefore describes the two actual exponents after encoding 1 and 2 as signs. For p=179 and q=181 the rows of the joint table are [492,3535] and [3445,450]: the exponents differ on 6,980 of 7,922 stages.

There is stronger local locking around x=3/2. Choose I=[3/2−p^(−1/2),3/2+p^(−1/2)) within (1,2) for large p; it still contains order p^(3/2) actual counts at depth two. Its bits disagree on a fraction 1−O(p^(−1/2)), and both marginals remain fair up to O(p^(−1/2)). Thus the joint law differs from the product law in total variation by 1/2−O(p^(−1/2)). The contrast is about a moving short window, not a claim about a full prime-power block or the existence of infinitely many twin primes.

```js
const counts=(p,q)=>{
  const t=[0,0,0,0];
  for(let n=Math.ceil(11*p*p/8);8*n<13*p*p;n++){
    if(n%p===0||n%q===0)continue;
    const m=n-(n%2===0);
    t[2*(Math.floor(m/p)%2)+Math.floor(m/q)%2]++;
  }
  return t.join();
};
if(counts(29,31)!=="18,91,71,15" ||
   counts(101,103)!=="154,1059,1135,152" ||
   counts(179,181)!=="492,3535,3445,450") throw Error("clock mismatch");
```
