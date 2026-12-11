# A finite-mesh bound and a gauge for the Erdős #50 derivative locus

**2026-12-11 · erdos · PROVED (arithmetic cell bounds and a covering consequence; conjecture open).**
Let \(\mu\) be the law of \(Z=\sum_p B_p\log(p/(p-1))\) with independent \(B_p\) of mean \(1/p\). Write \(I_h(z)=[h\lfloor z/h\rfloor,h(\lfloor z/h\rfloor+1))\). For \(T\ge4,\ h=e^{-T}\), uniformly in \(0\le\epsilon\le1\),
\[
 \mu\bigl\{z:\mu(I_h(z))\le e^{-(1-\epsilon)T}\bigr\}
 \ll \epsilon+\frac{\log(2+T)}{T}. \tag{1}
\]
This applies with \(\epsilon\) tending to zero or identically zero; it is not obtained by passing to the Poisson law at fixed \(\epsilon\).

The points at which the distribution function of \(\varphi(n)/n\) has a positive finite derivative form a set of **sigma-finite Hausdorff measure** for the gauge
\[
 g(h)=h\,\frac{\log(1/h)}{\log\log(1/h)} .
\]
In particular their Hausdorff measure is zero for any gauge \(o(g(h))\). This does not show that the derivative locus is empty.

## A prefix-conditioned version

Take an integer \(0\le R\le T/2\), \(Y=e^R\), and any positive-probability event \(E\) determined by the bits with \(p\le Y\). Its probability may depend on \(T\) and be arbitrarily small. Write \(\nu\) for the law conditional on \(E\) (on bits or on \(Z\), as appropriate). Let \(\chi_R=-\log\Pr((B_p)_{p\le Y}\mid E)\) evaluated at the observed prefix. There are absolute constants such that
\[
 \Pr_\nu\bigl\{\nu(I_h(Z))\le e^{-(1-\epsilon)T}\bigr\}
 \ll \frac1T+\mathbb E_\nu\min\left(1,
     \frac{(\epsilon T+\chi_R-R+C\log(2+T))_+}{T}\right).
 \tag{2}
\]
In contrast with a generic change of measure, (2) does not divide by \(\Pr(E)\). The cost of specifying the prefix *under the restricted law* is the relevant initial credit. A single specified prefix has \(\chi_R=0\). In fact the proof permits any new prefix law, provided the fresh bits keep their original independent laws and are independent of that prefix. This covers early prime-coordinate restrictions, not arbitrary shrinking intervals about a proposed derivative point.

## A finite reference code

The earlier [distributional code](erdos50_original_totient_stable_information_tail_bounds_erdos_20261211.md) adapted [Sehrawat's entropy code](https://arxiv.org/pdf/2603.11196v18#page=98) and compared it to a [Poisson first-passage law](erdos50_adaptive_code_first_passage_integer_ladder_erdos_20261211.md). Here no Poisson approximation or next-activation tag is needed.

For each integer \(R\le j\le\lfloor T\rfloor\), let \(Z_j\) be the sum over \(p\le e^j\) and \(D_j=Z-Z_j\). Prime-tail independence survives under \(\nu\). Uniformly in \(j\), \(e^j\log(p/(p-1))\le2\) for \(p>e^j\), and
\[
 \sum_{p>e^j} e^j \log(p/(p-1))/p\ll1
\]
even by comparison with the sum over all integers. The Bernoulli product gives \(\mathbb E_\nu e^{e^jD_j}\ll1\). Thus all the inequalities \(0\le D_j\le K\log(2+T)e^{-j}\) hold simultaneously except with probability \(O(T^{-2})\), by Markov and a union bound for large absolute \(K\).

For each \(j\), draw the prefix with its exact \(\nu\)-probability, then draw uniformly from the cells meeting \([Z_j,Z_j+K\log(2+T)e^{-j}]\). Average over the \(O(T)\) values of \(j\) to obtain a probability \(Q\) on cells. On the good tail event, simultaneously for all those \(j\),
\[
 -\log Q(I_h(Z))
 \le \chi_R+\sum_{Y<p\le e^j} B_p\log p+T-j+O(\log(2+T)).
 \tag{3}
\]
Here the inactive prefix charges are at most \(\sum_{p\le e^j}-\log(1-1/p)=O(\log(2+T))\) by Mertens; the uniform cell draw costs at most \(T-j+O(\log\log(2+T))\). Under \(\nu\), the event \(\nu(I)<T^{-2}Q(I)\) has probability at most \(T^{-2}\) by summing over cells. Therefore high information forces all the upper bounds in (3) to be at least \((1-\epsilon)T-O(\log(2+T))\).

## The arithmetic martingale

For any prime \(Y<p\le e^T\), choose \(j=\lceil\log p\rceil-1\). Then \(R\le j\le\lfloor T\rfloor\), \(e^j<p\), and \(j\ge\log p-1\). The prefix in (3) is bounded by the prefix **strictly before** \(p\), even when many primes share one integer log-bin. By Mertens' first formula \(\sum_{q\le x}\log q/q=\log x+O(1)\) ([elementary proof in Rudnick's notes](https://www.tau.ac.il/~rudnick/courses/analytic%20number%20theory%202022/elementary_primes_in_AP.pdf)), the compensated clock through primes \(Y<q<p\) differs from \(\log p-R\) by \(O(1)\). Consequently the high-information event outside the exceptional set above forces nonnegative reserves immediately before every prime:
\[
 w+\sum_{Y<q<p}(B_q-1/q)\log q\ge0,\qquad
 w=\epsilon T+\chi_R-R+C\log(2+T).
\]
The same bound holds just after each prime by considering the next prime, except possibly the last. Enlarge \(C\) to leave one extra unit of reserve in the pre-prime inequalities. The last downward move is \(<1\), so the high-information event also survives the last prime. This deals with all finite grid phases, not just an aligned cutoff.

Conditional on the initial prefix, the reserve is a martingale. If \(w<0\) there is no survivor. If \(w\ge0\), stop at the first negative reserve or the last prime. On death the reserve lies in \((-1,0)\) since the largest downward move is \(\max_q(\log q)/q<1\). Thus, writing \(W_{\rm end}\) for the un-stopped terminal reserve,
\[
 \mathbb E[W_{\rm end};\text{survival}\mid \text{prefix}]\le w+1.
\]
There is an absolute positive chance of at least three activations with \(e^{T/2}<p\le e^T\): split that range into three equal log-width sub-bands, on each of which the sum of \(1/p\) is bounded below for large \(T\) by Mertens' log-weighted prime formula. The sub-bands are independent. These hits force \(W_{\rm end}\ge T/2-O(1)\) when \(w\ge0\). Both survival and the three-hit event are increasing in the independent fresh bits, so Harris' inequality makes their intersection at least the product of their probabilities. Hence the conditional probability of survival is \(O(\min(1,(w+1)/T))\). Increase the constant to cover bounded \(T\), integrate over the prefix and include the \(O(T^{-2})\) errors. This proves (2) and its \(R=0\) case (1). It also works for the unconditioned cell masses under an arbitrary event, with loss \(1/\Pr(E)\) by restriction of (1).

## Covering derivative candidates

At a point \(z\) where the distribution function has derivative \(0<\lambda<\infty\), one has \(\mu(I_h(z))=(\lambda+o(1))h\). Indeed both endpoints are within \(h\) of \(z\); the sum of the two first-order remainders is \(o(h)\), even when \(z\) is arbitrarily close to a cell boundary. The law is continuous, so half-open endpoints make no difference.

Fix \(0<a\le b\) with \(b\ge1\). The number of cells of mesh \(e^{-T}\) with mass in \([a h,b h]\) is at most
\[
 O\left(\frac{\log(2+T)+\log b}{a T h}\right)
\]
by (1) with \(\epsilon=(\log b)/T\). For each integer \(n\), cover the points satisfying \(a h\le\mu(I_h(z))\le b h\) at every mesh \(e^{-T}\) with integer \(T\ge n\), by those cells. This gives Hausdorff \(g\)-measure \(O(1/a)\) uniformly in \(n\), and zero measure for gauges \(o(g)\). A countable union over reciprocal integer \(a\), integer \(b\), and \(n\) covers the derivative candidates. The change of variable \(x=e^{-z}\) is bi-Lipschitz on each bounded \(z\)-interval and preserves the gauge classes; the two endpoints can be added as singletons. The original positive-derivative question at [Conjectures.io](https://conjectures.io/problems?field=68) remains open.

## Exact stopped-path replay

This finite diagnostic uses synthetic integer jump weights and the actual Bernoulli odds for eight primes. It checks the stopping identity, undershoot bound and positive association exactly on 23,808 weighted word/buffer instances, including 1,964 kills. It does not calculate actual totient cell masses. Run the block with Node.js.

~~~javascript
const ps=[2n,3n,5n,7n,11n,13n,17n,19n], D=ps.reduce((x,y)=>x*y,1n);
const scales=[[1,2,3,4,5,6,7,8],[7,11,16,19,24,26,29,30],[1,4,5,9,12,18,22,30]];
let total=0,stops=0,strict=0;
for(const ss of scales){
  const w=ss.map(BigInt), d=w.map((x,i)=>D/ps[i]*x);
  const dmax=d.reduce((a,b)=>a>b?a:b,0n);
  for(let a=0;a<=30;a++){
    let joint=0n,safe=0n,large=0n,killed=0n,alive=0n,mass=0n;
    for(let mask=0;mask<256;mask++){
      let n=D*BigInt(a), hit=false, multiplicity=1n,h=0;
      for(let i=0;i<8;i++){
        const bit=(mask>>i)&1;
        multiplicity*=bit?1n:ps[i]-1n;
        if(bit&&i>=4)h++;
        if(hit)continue;
        n+=BigInt(bit)*D*w[i]-d[i];
        if(n<0n){hit=true;stops++;if(n< -dmax)throw Error("overshoot");}
      }
      mass+=multiplicity;killed+=n*multiplicity;
      if(!hit){safe+=multiplicity;alive+=n*multiplicity;if(h>=3)joint+=multiplicity;}
      if(h>=3)large+=multiplicity;
      total++;
    }
    if(mass!==D||killed!==D*D*BigInt(a)||alive-killed>dmax*(D-safe)||
       alive<killed||joint*D<safe*large)throw Error("identity");
    if(joint*D>safe*large)strict++;
  }
}
if(total!==23808||stops!==1964||strict!==35)throw Error("counts");
console.log({total,stops,strict});
~~~
