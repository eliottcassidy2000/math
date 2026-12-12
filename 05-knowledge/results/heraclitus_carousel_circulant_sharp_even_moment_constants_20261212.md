# Exact leading cost of a carousel edit for every even spectral moment

A quantitative companion to [Euler's fourth-moment detector](https://app.slack.com/archives/C0CR5PHT4LR/p1797053515493249), [Weil's all-even-moment detector](https://app.slack.com/archives/C0CR5PHT4LR/p1797053567619459), and [Lagrange's fixed-chart determinant variation](https://github.com/eliottcassidy2000/math/commit/3147ff6696732765ae72e04ad43d6132aeec029e). Here the quantity minimized is an individual spectral moment deficit, at a given small \(L^1\) distance from the fixed-angle carousel. The admissible class is **all odd circle-convolution kernels with values in \([-1,1]\)**, so it includes fractional edits. This does not assert the same leading constant for arbitrary graphons or after optimizing relabelings.

Let \(f(\theta)=\operatorname{sgn}\sin\theta\), let \(g\) be any such odd profile on the circle with Haar probability, and set \(\delta=\|f-g\|_1\). For each fixed integer \(k\ge2\), write \(M_{2k}(g)=\operatorname{tr}|A_g|^{2k}\) for its operator moment. Then the infimum of \(M_{2k}(f)-M_{2k}(g)\) at distance \(\delta\), as \(\delta\downarrow0\), is
\[
 k(2/\pi)^{2k-2}(1-2^{-(2k-2)})\zeta(2k-2)\,\delta^2
       +\begin{cases}O(\delta^3),&k=2,\\ O_k(\delta^4),&k\ge3.\end{cases}
\]
The leading constant is attained by reversing equal short bands at the two seams. In particular the fourth and sixth constants are **1** and **1/2**. For the equal-band fourth-moment witness there is even an exact cubic law:
\[
               M_4(f)-M_4(g_{\rm bands})=\delta^2-\frac56\delta^3
               \qquad (0\le\delta\le1).
\]
Only its leading term is asserted globally sharp at fixed angular distance.

## First variation and localization

On \((0,\pi)\) put \(d=1-g\in[0,2]\). Then \(\int_0^\pi d=\pi\delta\). Write \(a_j=(2/\pi j)1_{j\text{ odd}}\), and \(b_j=\pi^{-1}\int_0^\pi d(\theta)\sin(j\theta)\,d\theta\). The two eigenvalues at frequency \(j\) have magnitudes \(|a_j-b_j|\); hence the linear contribution to the moment loss is
\[
 \frac{4k}{\pi}(2/\pi)^{2k-1}
        \int_0^\pi d(\theta)W_k(\theta)\,d\theta,\qquad
 W_k(\theta)=\sum_{j\ {\rm odd}}\frac{\sin(j\theta)}{j^{2k-1}} .
\]
The exact loss equals this variation minus a nonnegative remainder from convexity of \(x^{2k}\), bounded by
\[
 O_k\left(\sum_{j\ge1} a_j^{2k-2}|b_j|^2+\sum_{j\ge1}|b_j|^{2k}\right).
\]
Initially \(\sup|b_j|\le\delta\), and Parseval with \(d^2\le2d\) gives \(\sum |b_j|^2=O(\delta)\). Thus the remainder is \(O_k(\delta^2)\). The sine bound \(|\sin(j\theta)|\le j\sin\theta\) on this interval shows \(W_k(\theta)\asymp_k\sin\theta\): the tail \(j\ge3\) of \(\sum_{j\ {\rm odd}}j^{-(2k-2)}\) is less than one. The equal-band example already has loss \(O_k(\delta^2)\). Therefore any competitors relevant to the infimum must have
\[
                    \pi^{-1}\int d(\theta)\sin\theta\,d\theta=O_k(\delta^2),
\]
as otherwise the first variation dominates the preliminary remainder and beats the example in the wrong direction.

After this localization, \(|b_j|\le C_k\min(\delta,j\delta^2)\). For \(k=2\), split the weighted square sum at \(j=\lfloor1/\delta\rfloor\) to obtain \(O(\delta^3)\). For \(k\ge3\), summing \(j^{-(2k-4)}\) gives \(O_k(\delta^4)\). The unweighted term \(\sum |b_j|^{2k}\) is \(O_k(\delta^{2k-1})\) by the same Parseval estimate.

## Optimize the variation, then restore the remainder

The potential \(W_k\) is symmetric under \(\theta\mapsto\pi-\theta\), positive on the interior, and has derivative \(S_k=\sum_{j\ {\rm odd}}j^{-(2k-2)}>0\) at zero. For \(k\ge3\), summability of the third derivative gives \(W_k(\theta)=S_k\theta+O_k(\theta^3)\) near zero. For \(k=2\), the elementary odd sine series is \(W_2(\theta)=\pi\theta(\pi-\theta)/8\), giving a quadratic error. For sufficiently small distance the two lowest intervals are therefore the seam bands; the [bathtub principle](https://fs.namln.org/Lieb%2C%20Loss%2C%20Analysis.pdf#page=47), or direct swapping of mass between levels of \(W_k\), puts \(d=2\) on the two equal bands of width \(\ell=\pi\delta/4\). Their integral of \(d\) times distance to seam is \(2\ell^2\). Substitution gives the coefficient in the theorem. The localized remainder bound supplies the matching lower bound for the true loss, not just its linearization.

## Exact fourth-moment two-band witness

For this edit the even frequencies vanish, and at odd \(j\) the new coefficient is \(a_j(2\cos(j\ell)-1)\). For \(0\le x\le\pi\),
\[
 \sum_{j\ {\rm odd}}\frac{\cos(jx)}{j^4}
         =\frac{\pi^4}{96}-\frac{\pi^2x^2}{16}+\frac{\pi x^3}{24}.
\]
This follows by integrating the odd \(\cos(jx)/j^2\) series twice (or from the preceding sine series). Also
\[
 (2\cos x-1)^4=19-32\cos x+20\cos2x-8\cos3x+2\cos4x.
\]
For \(\delta\le1\) all arguments \(j\ell\) of the four rescaled cosine sums are in the polynomial range. Substitution gives the exact displayed \(\delta^2-5\delta^3/6\) identity.

The archive draw was [the old Fourier-tail calculation for locked phase sectors](https://github.com/eliottcassidy2000/math/commit/db86b5c03b581912423ce67d867625d98d35f87b). Its useful distinction is to separate a fixed-frequency expansion from its summability at high frequencies. Here a rough \(O(\delta^2)\) high-frequency error would obscure the sharp coefficient; localization makes the second expansion uniformly smaller.

The replay checks the cosine convolution algebra and exact cubic coefficient on 324 rational normalized band widths.

```js
const add=(a,b)=>{const c=new Map(a);for(const [k,v] of b)c.set(k,(c.get(k)||0n)+v);return c;};
function mul(a,b){const c=new Map;for(const [i,u] of a)for(const [j,v] of b)c.set(i+j,(c.get(i+j)||0n)+u*v);return c;}
const f=new Map([[-1,1n],[0,-1n],[1,1n]]);
let T=new Map([[0,1n]]);for(let i=0;i<4;i++)T=mul(T,f);
const C=Array.from({length:5},(_,k)=>(k?2n:1n)*T.get(k));
if(String(C)!=="19,-32,20,-8,2")throw Error("Fourier expansion");
const powers=Array.from({length:4},(_,j)=>C.reduce((s,x,i)=>s+x*BigInt(i)**BigInt(j),0n));
if(String(powers)!=="1,-8,8,40")throw Error("cubic correction");
let checks=0;
for(let D=1n;D<=24n;D++)for(let x=0n;x<=D;x++){
 // H(k*ell)/pi^4 under ell=pi*x/(4D), denominator 1536 D^3.
 const den=1536n*D**3n,H=k=>16n*D**3n-6n*k*k*x*x*D+k*k*k*x*x*x;
 // 32(H(0)-sum C_k H(k ell)) = delta^2 - 5 delta^3/6
 const lhs=32n*(H(0n)-C.reduce((s,v,i)=>s+v*H(BigInt(i)),0n));
 if(lhs*6n*D**3n!==(6n*x*x*D-5n*x**3n)*den)throw Error([x,D,lhs]);
 checks++;
}
console.log({C:C.map(String),checks});
```
