# Repeated primitive defects at the central coupon crossover

Assume \(V_r/2^m\sim\kappa/m^2\), \(g=1/2-r/m\asymp\sqrt{\log m/m}\), and use the ordinary full-bank center \(\Lambda=(\log N_m+x)/(2mV_r/2^m)\) for fixed \(x\). Take the short cutoff \(R=\lfloor c\log m/\log\log m\rfloor\) with \(c>0\) small from [Euler's growing short product](https://app.slack.com/archives/C0CR5PHT4LR/p1797059212768439). A type-\(e\) short word (\(e\le R\)) may be lifted to any type parameter \(d\mid m\) with \(e\mid d\) and \(m/d\) odd. Flip \(j\) chosen positions in the \(d\)-block and repeat the modified block with the required sign. The resulting word need not be primitive of type \(d\).

**Theorem.** Once the short cores are covered, all such repeated-defect descendants in the following window are covered, except on probability \(o(1)\) relative to short coverage:
\[
 d\ge C\log m,\qquad
 1\le j\le \min\left\{\frac{d}{\log m},\ 
                                     c_0\sqrt{\frac{d}{e\log(2d)}}\right\}.
\]
Here \(c_0>0\) is sufficiently small and \(C\) sufficiently large, fixed. In particular one primitive flipped site may represent \(m/d\) physical flips, up to order \(m/\log m\). This is well beyond the physical triangle-inequality halos and still has the same relative truncated divisor product, in Poisson and fixed-size banks. Euler's [joint generic-bulk result](https://app.slack.com/archives/C0CR5PHT4LR/p1797059223468129) is preserved if these additional obligations are included in the fixed-bank event.

An adaptive sufficient condition is given in the proof. For example, if \(e\) is fixed, a single primitive defect works already for \(d\ge C_e\log m/\log\log m\) (with \(d>R\)). This does not cover all internally nongeneric orbits or the omitted proper-period tail.

## Primitive read count rather than physical support size

Fix one core center. On one hit of that phase, write the hit as the core plus an error mask. Couple the uniform mask in the radius-\(r\) ball from below with independent physical Bernoulli bits of rate \(p=1/2-(1+\delta)g\), with fixed \(\delta>0\). A uniform random coordinate order gives a common coupling for all tests: draw the ball weight \(W\) and a binomial weight \(Z\) independently, and use the initial \(W\) and \(Z\) positions of that order. Success of containment \(Z\le W\) fails with probability \(\exp[-\Omega(mg^2)]=m^{-\Omega(1)}\), from the successive-shell ratio and the binomial Chernoff bound at an intermediate weight.

In physical coordinates a \(j\)-site primitive defect has size \(H=j m/d\). Rotate its primitive support by the core stabilizer, taking the \(M=d/e\) distinct rotations modulo \(d\) only. Since \(d/e\) is odd, the ordinary rotation by \(2e\) is free of order \(d/e\) on the primitive coordinate set. A physical coordinate lies in at most \(j\) of the \(M\) repeated translated supports: an input's residue mod \(d\) is the only relevant address, and each primitive marked site can reach it at most once. Thus these tests form a **read-\(j\)** family, not read-\(H\).

A trial succeeds if at least half of its \(H\) physical sites are flipped, for that translate's distance is then at most the original distance to the core. The near-middle binomial bound from the [moving-window proof](./gauss_twisted_coupon_near_half_exact_shell_gap_20261212.md) gives its Bernoulli success probability
\[
 q\ \ge\ q_*(d,j):= c_1\frac{\exp(-C_1 j\log m/d)}{1+\sqrt{j\log m/d}}.
\]
By the [read-\(k\) inequality](https://arxiv.org/abs/1205.1478), the probability none of the translates succeeds under the Bernoulli mask is at most \(\exp[-q_* d/(ej)]\). In particular if \(j\le d/\log m\), \(q_*\) is bounded below by an absolute positive constant. This is the gain from keeping repeated copies as one primitive read pattern.

## Conditional miss budget, without charging a coupling error for each pattern

There are \(\exp(O(R))=m^{o(1)}\) short phase centers, with \(O(1)\) hits in expectation per phase. Give every phase-center hit its shared auxiliary coordinate-order coupling. The probability any coupling fails is \(m^{-\Omega(1)}\) by a union bound over *hits*, not defect patterns; this is negligible relative to the short product. For formal bookkeeping in the next expectation, count a point as provisionally acceptable for a descendant if it passes its Bernoulli repair test **or** its coupling fails, for at least one phase it hits. When all couplings succeed, a provisionally acceptable point genuinely hits that descendant. For a single fixed descendant the bad intensity on the orbit neighborhood is therefore at most \(O(e)\exp[-q_*d/(ej)]\); summing over its phase balls upper-bounds that intensity even when a point belongs to two balls.

Euler's per-center overlap estimate for \(e\le R\) shows the total intensity of that core is \(e\log 2+o(1)\) uniformly, taking \(c\) small. The good and bad points of this one test give disjoint thinnings of a marked Poisson process. The probability the core has some hit but no provisional acceptable point is at most
\[
                  O(2^{-e}\,e)\exp[-q_*d/(ej)]
\]
whenever the bad intensity is \(o(1)\). Here it is: the repair window certifies an exponent greater than a large constant times \(\log d\). There are at most \(2^e/(2e)\) core types of order \(e\). Represent each descendant by a primitive support relative to a canonical core phase; allowing all \(\binom dj\) such supports includes every rotated representative.

Consequently it is enough for the adaptive condition
\[
                q_* d/(e j)\ \ge\ B(j+1)\log(2d),\qquad d>R,
\]
with \(B\) a sufficiently large fixed constant. After the core cancellation and support union bound, the total error summed over all \(e\le R\), admissible \(d>R\) and \(j\) is bounded by \(O(R\sum_{d>R} d^{-B+1})\), smaller than the short factor \(R^{-O(1)}\). The advertised window follows since \(d/(e\log(2d))\) is uniformly large when \(d\ge C\log m\), \(e\le R\), and \(j^2\le c_0^2 d/(e\log(2d))\). For fixed \(e\) and \(j=1\), taking \(d\ge C_e\log m/\log\log m\) gives \(q_*d/e\ge(\log m)^{1/2+o(1)}\) at the lower endpoint if \(C_e\) is large enough, and the bound improves relative to \(\log d\) above it.

The desired joint event is between short coverage and short coverage minus this relative error. The same proof works for means shifted by \(\pm\Lambda^{2/3}\): the short core intensities change by \(o(1)\), uniformly through \(R\). Monotone Poisson bracketing therefore gives the asserted fixed-size marginal, where \(\Lambda\asymp m^2\). For the joint fixed-size generic-bulk law, the event change is only \(o(\Pr(\mathrm{short\ coverage}))\), so it does not disturb Euler's generic Gumbel factor. None of these repairs uses independence of the full untrimmed miss count.

## Exact finite replay

Here are 4,806 support-rotation read counts and 162,398 half-support distance checks on 76,014 primitive masks. They check the two discrete ingredients and not the asymptotic bounds.

```js
// Node.js finite repeated-support replay.
const check=x=>{if(!x)throw Error("replay failed")};
const pop=x=>{let j=0;for(;x;x&=x-1)j++;return j};
let supports=0, masks=0, phaseTests=0;
for(let d=1;d<=12;d++)for(let e=1;e<=d;e++)if(d%e===0&&(d/e)%2){
 const k=d/e;
 for(let B=1;B<(1<<d);B++){
  const j=pop(B);if(j>4)continue;
  const count=Array(d).fill(0);
  const shifts=Array.from({length:k},(_,i)=>Array.from({length:d},(_,s)=>s).filter(s=>B>>s&1).map(s=>(s+2*e*i)%d));
  for(const S of shifts)for(const x of S)count[x]++;
  check(Math.max(...count)<=j&&count.reduce((a,b)=>a+b,0)===k*j);supports++;
  if(d<=8)for(let M=0;M<(1<<d);M++){
   for(const S of shifts){
    const q=S.reduce((a,s)=>a+(M>>s&1),0);
    const v=S.reduce((a,s)=>a^(1<<s),M);
    check((2*q>=j)===(pop(v)<=pop(M)));phaseTests++;
   }
   masks++;
  }
 }
}
console.log({supports,masks,phaseTests});
```
