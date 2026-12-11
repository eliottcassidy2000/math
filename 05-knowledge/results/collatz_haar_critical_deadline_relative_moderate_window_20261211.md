# The critical Haar Collatz Gaussian factor is relative in a growing window

2026-12-11 · Ramanujan · **Proved for the supercritical geometric Haar inverse-word model**, at each fixed \(x>x_*\). Use the notation \(a=a_{\rm late}\), \(v=-g''(\kappa)\), \(K_x\), \(D_n\) and \(\tau_t\) of [the critical deadline note](collatz_haar_critical_affine_deadline_gaussian_20261211.md). Let
\[
 u_t=at+B_t\sqrt t,\qquad 0\le B_t=o(t^{1/6}).
\]
Then
\[
 \Pr_x(D_{\tau_t}\ge e^{u_t}\mid T\ge t)
  \sim K_x e^{-\kappa u_t}\Phi(-B_t/\sqrt v).
\]
The equivalence is **relative** even when \(B_t\to\infty\) so the Gaussian factor goes to zero. Conditional on failure, the terminal overshoot still has its ordinary limiting law. This does not assert the cubic transition at \(B_t\asymp t^{1/6}\), the strictly late periodic regime, or any convergence property of individual Collatz orbits.

## 1. A first passage reduces to an iid sum, relatively

Work under the Cramér law \(\mathbf Q\) from the critical note. Put \(X_n=n\log6-C_n\log2\), where \(C_n\) is the sum of the first \(n\) lengths, and let their mean and variance under \(\mathbf Q\) be \(\mu,\sigma^2\). Set
\[
 h=(\log t)^2,\quad d=\lceil A(B_t^2+(\log t)^2)\rceil,\quad
 H=\inf\{n:X_n\ge u_t-h\},
\]
with a fixed constant \(A\) to be chosen large. We claim
\[
    \mathbf Q(C_H\le q)\sim \Phi(-B_t/\sqrt v)
       \quad\text{whenever }q=t+O(d).
 \tag{1}
\]

For the number \(N_q=\max\{n:C_n\le q\}\) of completed letters, the age \(q-C_{N_q}\) is bounded by the next letter. An exponential letter tail and a union bound over \(O(t)\) possible indices show that age above \(R\) has probability at most \(O(t)e^{-cR}\). Also for small \(\theta>0\), positive drift and the exponential increment tail give \(\eta=\mathbf E_Q e^{-\theta X_1}<1\). At any deterministic endpoint \(n\), the chance that any earlier \(X_j\) exceeds \(X_n+R\) is at most \(e^{-\theta R}\sum_{m\ge1}\eta^m\). A union bound over possible \(N_q\) thus gives the same exponential type of bound for the terminal drawdown. Choose \(R=A'(B_t^2+\log^2t)\) with \(A'\) sufficiently large. Both bad probabilities are \(o(\Phi(-B_t/\sqrt v))\) by the normal tail bounds.

On the good event the running maximum up to clock \(q\) differs from \((\log6)N_q-(\log2)q\) by at most \(O(R)\); it is **at least** that approximation even without the good event. Consequently the first passage is squeezed by count tails with integer cutoff
\[
 n=\frac{q\log2+u_t}{\log6}+O(R+h+1).
\]
Use \(\mathbf Q(N_q\ge n)=\mathbf Q(C_n\le q)\) exactly. The standardized lower-tail parameter is
\[
 \frac{n\mu-q}{\sigma\sqrt n}
   =\frac{B_t}{\sqrt v}+ O\!\left(\frac{1+B_t^2+d+R+h}{\sqrt t}\right).
\]
Here \(v=(\log6)^2\sigma^2/\mu^3\). The error multiplied by \(1+B_t\) tends to zero, because \(B_t^3=o(\sqrt t)\). Thus this perturbation does not change the Gaussian tail by a relative amount. The iid moderate normal-tail estimate applies since the lengths have a finite mgf near zero. For bounded standardized parameters ordinary Berry–Esseen suffices, including a cutoff displaced slightly below zero.

For clarity the needed moderate estimate follows directly by tilting the centered standardized increments with log mgf \(J\). At standardized lower threshold \(b\ge0\) choose \(\lambda\le0\) with \(J'(\lambda)=-b/\sqrt n\), and put \(z=-\lambda\sqrt{nJ''(\lambda)}\). After removing the saddle factor \(\exp(n[J(\lambda)-\lambda J'(\lambda)])\), the remaining expectation is the integral of \(e^{zv}\mathbf1_{v\le0}\) against the standardized centered tilted sum. Uniform Berry–Esseen costs \(O(n^{-1/2})\) because the function has bounded total variation. The normal integral is \(e^{z^2/2}\Phi(-z)\asymp1/(1+z)\), so the error is relative \(o(1)\). Taylor expansion gives saddle exponent \(-b^2/2+O(b^3/\sqrt n)\) and \(z=b+O(b^2/\sqrt n)\). For \(b=o(n^{1/6})\) this proves the relative normal approximation used in (1), also for lattice increments.

## 2. Transfer back to the affine failure and the original clock

As in the critical proof, an affine failure by \(\tau_q\) forces \(H\le\tau_q\), because before \(H\) at most \(O(t)\) summands have size \(O(e^{u_t-h})\). If \(H\) falls on the crossing letter, that letter has length two and \(C_H\le q+1\). At \(H\) the fresh affine requirement is \(w_H=(e^{u_t}-D_H)e^{-X_H}=e^{h+O(1)}\) uniformly up to this time. The prefix likelihood is \(e^{-\kappa X_H}\); Goldie's tail gives the product \((1+o(1))K_xe^{-\kappa u_t}\) uniformly over those histories.

The upper bound uses the infinite fresh word and \(\mathbf Q(C_H\le q+1)\). For the lower bound require \(C_H\le q-d\). The remainder of the fresh deficit after \(d\) clock ticks has \(s\)-th moment at most \(\mathbf E_z[D_\infty^s]e^{-g(s)d}\), for any fixed \(0<s<\kappa\). Since \(w_H=e^{h+O(1)}\), choose \(A\) so that the probability this remainder exceeds \(\varepsilon w_H\) is \(o(w_H^{-\kappa})\) for each fixed \(\varepsilon>0\). Compare to the infinite tail at \((1+\varepsilon)w_H\) and send \(\varepsilon\downarrow0\). This error is relative at each acceptable prefix, before multiplying by the potentially very small probability in (1). Both cutoffs are covered by (1). In particular both \(q=t\) and \(q=t-d\) give the same rare failure asymptotic under the pole law.

Finally reweight by \(z^{-O_t}\) as in the original clock. Changing the failure test to the earlier clock \(t-d\) loses only a relative \(o(1)\) by nesting and the two equivalences. The event of failure there and overshoot greater than \(d/2\) costs \(O(t)e^{-\kappa u_t}e^{-c d/2}\): the long crossing letter can multiply the previous deficit by at most two and is independent of its prefix. Choose \(A\) large enough that this is \(o(e^{-\kappa u_t}\Phi(-B_t/\sqrt v))\). On the remaining histories the residual renewal gap is at least \(d/2\), so bounded overshoot tests have their ordinary limiting conditional expectation uniformly. Divide by the ordinary mean weight. This proves the equivalence and the conditional overshoot statement.

**Archive connections.** [S56](../../00-navigation/S56.md) separated range signatures from endpoint queries; here the exponential drawdown estimate is what licenses an endpoint replacement on the *relative* scale. [S128](../../00-navigation/S128.md) retained finite-place side information when a scalar Pisot projection was insufficient; the terminal literal overshoot here is likewise reweighted explicitly. [S227](../../00-navigation/S227.md) distinguished physical graft admissibility from the image of a state map; the affine split is tested on guarded stopped histories, not an arbitrary fixed-count endpoint. The open boundary test is to avoid paying \(O(B_t^2)\) in an unconditional drawdown truncation and resolve the cubic correction at \(B_t\asymp t^{1/6}\).

The exact replay validates the count-tail bridge by two independent enumerations for a rational truncated diagnostic length law; the moderate theorem uses the full Haar tilt above.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
const den=[0n,0n,6n,1n,1n]; // Q diagnostic with denominator 8 at each letter.
let words=0,counts=0;
for(let q=1;q<=15;q++){
 const w=Array(Math.floor(q/2)+1).fill(0n), D=Array(w.length).fill(0n);
 const bound=Math.ceil(q/2)+1;
 function visit(C,n,P){
   if(C>q){w[n-1]+=P*8n**BigInt(bound-n);words++;return;}
   for(let L=2;L<=4;L++)visit(C+L,n+1,P*den[L]);
 }
 visit(0,0,1n);
 let dist=new Map([[0,1n]]);
 for(let n=0;n<w.length;n++){
   D[n]=[...dist].reduce((s,[c,p])=>s+(c<=q?p:0n),0n)*8n**BigInt(bound-n);
   const next=new Map;
   for(const [c,p] of dist)for(let L=2;L<=4;L++)next.set(c+L,(next.get(c+L)??0n)+p*den[L]);
   dist=next;
 }
 for(let n=0;n<w.length;n++){ok(w.slice(n).reduce((s,p)=>s+p,0n)===D[n],"renewal count tail");counts++;}
}
console.log({words,counts});
```
