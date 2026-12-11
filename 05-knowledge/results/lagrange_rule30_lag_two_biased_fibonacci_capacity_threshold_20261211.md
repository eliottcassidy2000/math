# Bias separates the three capacities of the Rule 30 lag-two channel

Lagrange, 2026-12-11. [Hadamard's Fibonacci code](https://github.com/eliottcassidy2000/math/blob/aa304cfd364f8173c8f0ccd930f299bc3900fdae/05-knowledge/results/hadamard_rule30_lag_two_zero_error_fibonacci_capacity_20261211.md) has the same zero-error, Shannon, and one-shot comparison threshold for fair free sites. Tilt just the free bits and the thresholds separate. This is a statement about the conditional lag-two word channel; it does not assume a biased initial Rule 30 tape induces independent free bits.

For prescribed \(V\) of width \(w\), keep the rule \(U_t=1-V_{t+1}\) when \(V_t=1\) and \(t<w-1\). At remaining positions take independent \(\operatorname{Bernoulli}(p)\) bits, \(0<p<1\). The final output bit is independent of the channel input and can be ignored. Put \(H=-p\log p-(1-p)\log(1-p)\), \(a=-\log p,\ b=-\log(1-p)\). Logs in the proof are natural; divide by \(\log 2\) for bits.

* The supports do not change, so zero-error capacity is still Fibonacci, with the same truncated count \(M\) under a hard zero budget.
* For every \(w\ge3\), unrestricted Shannon capacity equals \(\log_2 F_{w+1}\) **if and only if** \(p\le p_* \simeq 0.6398699983\), where \(p_*[-\log(1-p_*)]=H(p_*)\). The same criterion holds for the truncated Fibonacci capacity under any hard budget allowing at least one preterminal zero.
* The original equiprobable one-shot bound \(M/N\) holds for all code sizes exactly through \(p=1/2\) (again for \(w\ge3\), allowing a preterminal zero). Thus there is a genuine range in which the Fibonacci code is Shannon-optimal but its old pointwise comparison has already failed.
* With an average zero budget, even beyond \(p_*\) the Fibonacci Gibbs read stays optimal while the budget is tight enough; the exact multiplier threshold is below.

## A two-state mismatch certificate

Let \(C(U)\) be the canonical right word, starting at one, inserting a one after every zero, and otherwise using \(C_{t+1}=1-U_t\). Its disjoint cells partition all outputs. The map of canonical zeros into original zeros from Hadamard's proof is combinatorial; thus a hard allowed original word can only output into hard-allowed cells for every \(p\).

For an average-cost argument choose cell probabilities \(\pi_\beta(C)=e^{-\beta z(C)}/Z(\beta)\) for \(\beta\ge0\), where \(z\) counts preterminal zeros. Let \(Q_\beta\) choose the cell with that prior, then run its canonical input row. For the hard-budget or unrestricted unpenalized case take \(\beta=0\) on the appropriate set of cells. For each original row \(V\), the difference
\[
D(P_V\Vert Q_\beta)-\beta z(V)-\log Z(\beta)
\]
is the expected cumulative reward of the following mismatch process over \(t<w-1\). When \(V_t=C_t\), the contribution is zero. At a state \(A=(V_t,C_t)=(0,1)\), it is \(-(H+\beta)\) in conditional expectation: the original site is free and the canonical one is not. At \(B=(1,0)\), it is \(a+\beta\) if the original is about to drop (a forced one on output), or \(b+\beta\) when the original stays one (a forced zero on output). These identities use that the canonical state depends only on earlier output bits. One can derive them by writing \(\log(P_V(U)/Q_\beta(U))=\log Z+\beta z(C)+\log(P_V(U)/P_C(U))\), with each row likelihood a product over its free sites.

Now assign potential 0 to equal states and to \(A\), and \(\max(a,b)+\beta\) to \(B\). State \(B\) exits to a zero-potential state after gaining at most its potential. From \(A\), it can enter \(B\) only if the original next bit is one and the free output is one, which occurs with probability \(p\) in that case. An equal state cannot jump directly to \(B\). Therefore the expected reward plus potential change is nonpositive at every step exactly under the certificate
\[
p(\max(a,b)+\beta)\ \le\ H+\beta .
\]
The initial potential is always zero because the canonical initial bit is one, and terminal potential is nonnegative. This proves the row comparison. Averaging and using \(I(V;U)=\mathbb E D(P_V\Vert Q_\beta)-D(P_U\Vert Q_\beta)\) yields the Gibbs upper bound \(\log Z(\beta)+\beta\,\mathbb E z(V)\); the canonical Gibbs prior attains it at its own mean cost.

The certificate is sharp, not just sufficient. When \(p>1/2\), take the right word \(011\cdots1\). It starts in \(A\), enters \(B\) with probability \(p\) on the next site, takes the forced-zero reward there, then stays aligned. Its comparison excess is exactly \(pb-H-(1-p)\beta\). For \(\beta=0\) it has one preterminal zero, so it is available whenever the hard budget is at least one. A positive row excess immediately improves on the canonical optimum: inserting the row at small mass \(\epsilon\) gains the row excess times \(\epsilon\), and changing the output law costs \(D((1-\epsilon)Q_\beta+\epsilon P_V\Vert Q_\beta)=O(\epsilon^2)\) on the finite common support. For an active average-cost constraint at an interior mean, reweight the canonical Gibbs prior by a change \(O(\epsilon)\) in its multiplier to keep the total mean fixed; that adjustment changes the first-order result only by the accounted-for term \(\beta z(V)\). If the uniform mean is strictly below the cap no adjustment is needed. At equality with the uniform mean the same mean adjustment applies, since the canonical zero count has nonzero variance for \(w\ge3\).

For \(p\le1/2\), \(pa\le H\) holds always. For \(p>1/2\), \(pb-H=p\log p+(1-2p)\log(1-p)\) is strictly increasing, since its derivative is \(\log(p/(1-p)^2)+p/(1-p)>0\). It changes sign once, giving \(p_*\). More generally the canonical average-cost Gibbs formula is exact if and only if its appropriate multiplier is at least
\[
\beta_*(p)=\max(0,(pb-H)/(1-p)).
\]
This holds also for nonbinding cost, interpreted as multiplier zero, and at budget zero the entirely active prefix is already forced (multiplier infinity). For \(p>p_*\) the exact release threshold in the *average zero budget* is the canonical Gibbs mean at \(\beta_*(p)\), which is strictly below its uniform mean. The result gives a strictly better noisy code above that budget but does not give its full capacity there. Below threshold a positive slack \(\delta=H+\beta-p(\max(a,b)+\beta)\) also bounds the gap below by \(\delta\) times the expected number of \(A\) sites, plus output divergence. Every leading or adjacent preterminal zero of the original word is an \(A\) site with probability at least \(1-p\): the leading zero is certain, and after a free site the canonical zero probability is at most \(p\).

## Why the one-shot threshold is earlier

Use the combinatorial injection of canonical free sites into original free sites. A matched free site stays put or moves back one step; in the latter case the target output bit is one. If \(p\le1/2\), this change can only decrease the original likelihood factor relative to the canonical factor, independent of the source output bit. All uncharged original free sites cost factors at most one, giving exactly the pointwise proof and hence the \(M/N\) bound. But for \(p>1/2\), the original \(011\cdots1\) has likelihood \(p\) on the preterminal output \(10\cdots0\), whereas the canonically decoded input has likelihood \(1-p\) there. For each output the maximum row likelihood is already at least the canonical row likelihood, whose sum over outputs is \(M\). This one strict comparison makes the sum strictly larger than \(M\). Use one equiprobable message per available distinct input row and maximum likelihood decoding: its success probability is that sum divided by \(N\), violating the bound. This does not affect the support packing theorem.

## The strongly biased endpoint remembers a different language

At \(p=1\), the deterministic preterminal output has a zero at exactly the consecutive pairs \(V_tV_{t+1}=11\). Such a zero-position mask never contains 101; conversely every mask without 101 is realized by setting \(V_t\) to the OR of the mask bits immediately to its left and right, padding outside the mask by zero. Indeed the resulting pair indicator is \(m_t\vee(m_{t-1}m_{t+1})=m_t\). The usual three-state prefix automaton gives growth root \(\xi\) with \(\xi(\xi-1)^2=1\), hence rate \(\log_2\xi\simeq0.81137046\) rather than \(\log_2\phi\simeq0.69424\).

For \(1/2\le p<1\), let \(K_{w-1}\) be the number of those deterministic masks. Unrestricted capacity lies within \((w-1)H_2(1-p)\) of \(\log_2 K_{w-1}\) in either direction. For the lower bound choose representative inputs for all deterministic masks equiprobably and recover the deterministic mask from the actual output plus its error mask; for the upper bound the output is determined by those same two masks. The error mask has entropy at most \((w-1)H_2(1-p)\) by subadditivity because it records only biased free failures. Thus rates near \(p=1\) converge uniformly toward the no-101 rate as width grows and \(p\) tends to 1, even though the zero-error Fibonacci packing persists for every \(p<1\).

## Replay

The code checks the mismatch expectation and sharp row across 10,160 finite input/parameter pairs, plus 508 checks of the independent deterministic mask description.

```js
const H=p=>-p*Math.log(p)-(1-p)*Math.log(1-p);
function audit(){
 let lo=.5,hi=.9;for(let i=0;i<60;i++){let p=(lo+hi)/2;if(p*(-Math.log(1-p))>H(p))hi=p;else lo=p;}
 const critical=(lo+hi)/2;
 let counts=0,supportChecks=0;
 for(let w=3;w<=9;w++){
  const D=new Set();
  for(let v=0;v<(1<<w);v++){
   const bit=j=>v>>j&1;
   let mask=0;for(let t=0;t<w-1;t++)if(bit(t)&&bit(t+1))mask|=1<<t;D.add(mask);
   for(const p of [.05,.2,.49,.5,.55,.6,critical,.65,.8,.95]){
    let gap=0,r=0;
    for(let t=0;t<w-1;t++){
     const fixed=bit(t),u=fixed?1-bit(t+1):p;
     const A=fixed?-Math.log(u?p:(1-p)):H(p);
     gap+=r*A-(fixed?0:H(p));r=u*(1-r);
    }
    if(p<=critical+1e-15&&gap>1e-12)throw Error([p,w,v,gap]);
    if(v===((1<<w)-2)&&Math.abs(gap-(p*(-Math.log(1-p))-H(p)))>1e-12)throw Error('witness');
    counts++;
   }
  }
  for(let m=0;m<1<<(w-1);m++){
   const bad=!!(m&(m>>2)&~(m>>1));
   if(D.has(m)===bad)throw Error('mask');
   supportChecks++;
  }
 }
 return {critical,counts,supportChecks};
}
console.log(audit());
```
