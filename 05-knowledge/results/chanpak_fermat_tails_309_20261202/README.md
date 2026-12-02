# A Fermat obstruction for periodic tails in the whole 309-loss bank

The [absolute-switch bank](../chanpak_absolute_entropy_27_31_33/TAIL.md) uses 26 kernels and 52,570 right-seed signatures. It certifies a contiguous finite strong-switch interval through \(99,999,999\), with all 309 losses in its full infinite tail menu. The [fixed-loss obstruction](../chanpak_absolute_entropy_27_31_33/DENSITY.md) does not settle the union. Here is a different obstruction that does hold **simultaneously across the whole bank**: neither \(2^n+1\) nor \(7(2^n+1)\) admits infinitely many hits from any single pumped binary tail, even with arbitrary fixed prefix and suffix. In fact the set of exact witness words for either tower has **no infinite regular sublanguage**. This restricts how a proof of coverage could work; it does not say arbitrary tails miss infinitely many tower values.

## 1. A mixed repeated block pays a strictly positive linear cost

Write a lower height as \(P(Y)=B+\beta Y+\alpha F(Y)+\gamma(Y\bmod2)\), where the bank has \(\alpha\) odd, \(\beta>7\), and
\[
 F(2v+1)=F(v),\qquad F(2v)=F(v)+v+(v\bmod2).
\]
For a fixed repeated block of width \(k\), write \(D=2^k\), let \(u\) be its value, \(C=D-1-\operatorname{rev}_k(u)\), and \(\eta=[u<D/2]\). Appending it sends
\[
 Y\mapsto DY+u,\qquad F(Y)\mapsto F(Y)+CY+F(u)+\eta(Y\bmod2).
\]
After the first copy the last parity is fixed. After \(j\) repeats and any fixed final suffix the height has shape
\[
                         aD^j+\alpha\delta j+b,
 \qquad \delta=F(u)+\eta(u\bmod2)-\frac{Cu}{D-1},
\]
with \(a>0\) for an unbounded positive-input ray. The fixed last suffix only changes the exponential and constant coefficients because it changes \(F\) by a function affine in \(Y\) and the fixed parity.

**The drift \(\delta\) is strictly positive for every mixed block** \(0<u<D-1\). Index the block from its least significant site \(i=0\). For each zero \(u_i=0\), the first inversion term contributes \(\lfloor u/2^{i+1}\rfloor\); the adjacent correction over all zeros plus the seam correction counts the cyclic runs of zeros. Meanwhile
\[
 \frac{Cu}{D-1}=\sum_{i:u_i=0}
       \left(\left\lfloor\frac{u}{2^{i+1}}\right\rfloor
              + f_i\right),
 \qquad
 f_i=\frac{(u\bmod2^{i+1})+u/(D-1)}{2^{i+1}} .
\]
At a zero, \(f_i<1/2\), and across consecutive zeros in the increasing-index direction it halves. This includes a run crossing the end: when the high and low bits are zero, \(f_{k-1}=u/(D-1)\) and \(f_0=f_{k-1}/2\). Each zero-run therefore contributes strictly less than 1 to \(\sum_i f_i\). Subtracting leaves positive drift. For pure zero or pure one blocks the drift is zero.

If \(aD^j+\alpha\delta j+b=c(2^{n_j}+1)\) at infinitely many repeat counts and \(c=1\) or \(7\), then \(2^{n_j-kj}\to a/c>0\) along those counts. Powers of two cannot accumulate at a positive finite number, so this ratio is eventually constant on the successful subsequence. Consequently \(\delta=0\), excluding every mixed block for **every** profile. This also rules out repeating a mixed block only at the Fermat exponents \(n=2^t\); it does not rely on exponent density.

## 2. The complete affine-ray test for single-symbol blocks

It remains to test \(Y=a2^r+b\) with *arbitrary fixed* positive integer \(a\) and integer offset \(b\), which includes all fixed zero-run or one-run pumps and their endpoints. For \(b>0\) take \(w=\operatorname{bitlength}(b)\). The coefficient of \(2^{r-w}\) in \(P\) is
\[
                a\,[\,(\beta+\alpha)2^w-\alpha\operatorname{rev}_w b\,].
\]
The bracket is odd (the reversal is odd) and exceeds 7, so it cannot divide the odd factor \(c\) of a successful leading term \(c2^n\). For \(b=-d<-1\) take \(w=\operatorname{bitlength}(d-1)\). Write the growing suffix as a run of ones followed by the \(w\)-bit word \(2^w-d\). The coefficient becomes
\[
                      a[\,\beta2^w+\alpha\operatorname{rev}_w(d-1)\,],
\]
again with odd bracket greater than 7. Thus only offsets \(b=0,-1\) survive. These expressions follow by two applications of the same exact append formula above; in the limit comparison the coefficient and constant both have to match.

For \(b=0,-1\), the odd part \(u_0\) of \(a\) must divide \(c\), so it is 1, or 7 when \(c=7\). The coefficients and offsets reduce to the following complete test. Write \(\operatorname{oddpart}(v)\) for the odd part of a positive integer.
\[
\begin{array}{c|c|c}
b & \text{required odd part} & \text{required constant term}\\
0& \operatorname{oddpart}(u_0(\beta+\alpha))=c&
 B-6\alpha[u_0=7]=c\\
-1& \operatorname{oddpart}(u_0\beta)=c&
 B-\beta+\gamma+4\alpha[u_0=7]=c
\end{array}
\]
Indeed for \(a=u_0 2^t\), \(F(a)-a+(a\bmod2)\) is 0 or \(-6\), respectively, and \(F(a-1)\) is 0 or 4. The exact coefficient census of **1,366,600 distinct lower formulas over 309 losses** finds nobody passing both tests. This finite check covers all choices of fixed \(a,b\), not just small prefix widths.

Together these results imply the regular-language claim: if an infinite regular language of canonical binary words consisted entirely of exact tower witnesses for a given profile, pumping any sufficiently long accepted word would give a fixed prefix, nonempty repeated block, and fixed suffix yielding infinitely many such words. The result excludes all such pumps. The same applies if the profile is chosen by a finite tag, by restricting to one profile with an infinite sublanguage. It does **not** exclude an algorithm with growing state, or a finite-state generator of a superset followed by an unbounded arithmetic filter.

## 3. Absolute prime and near-Fermat examples still pass

The exclusion is about infinite families of inputs, not about the targets themselves. Direct coefficients and marked graph recipes in the replay give:
\[
\begin{array}{r|r|r}
\text{lower}&\text{upper}&\text{loss}\\
65,537&65,545&8\\
458,759&458,767&8\\
4,294,967,297&4,294,967,321&24\\
30,064,771,079&30,064,771,081&2
\end{array}
\]
The first pair is the prime \(65,537\) and its septuple, with shared loss 8. The other two are \(2^{32}+1=641\cdot6,700,417\) and its septuple; these are not prime and seven-times-prime examples. No infinitude of Fermat primes is assumed. The 4,294,967,297 and 30,064,771,079 examples are individual heights, not an extension of the contiguous strong-switch certificate.

To reproduce with the existing bank:
~~~sh
cd ../chanpak_absolute_entropy_27_31_33
python3 -B tail_targets.py --kernels-through 7 --order 8 --emit | python3 -B ../chanpak_fermat_tails_309_20261202/check.py
~~~
The present replay used an independent canonical augmentation generator (sort by outdegree before minimizing over equal-score permutations) in place of gentourng and reproduced the same kernel, seed, formula and loss counts. It also verifies the actual supplied switch profiles, their single changed arc, and the strong realizations of the four examples.

**Open:** whether the 309 losses cover all sufficiently large odd lower heights when arbitrary binary tails are allowed. In particular no infinite family of genuinely missed prime or prime-septuple values follows merely from the periodic-tail obstruction. Any proof by a repeating word recipe for these towers now has to leave that architecture.
