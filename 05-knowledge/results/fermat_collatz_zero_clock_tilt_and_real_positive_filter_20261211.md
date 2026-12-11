# The long zero-draw clock and the real-positive obstruction use different tilts

Use [Cauchy's zero-draw Haar reference](cauchy_collatz_zero_draw_haar_cylinders_and_root_budget_20261211.md), not the native ROOT law. The nonroot rules are \(y\mapsto(2^a y-1)/3\), with \(a=1,2\) on the two nonzero residue balls and stop on the third. An ordered word of \(n\) branches has Haar mass \(3^{-n}\). Let \(C_n=\sum_{i\le n}(a_i+1)\) be the literal clock, \(T\) the clock at stop, and when \(T>t\), let \(N_t\) be the first index with \(C_{N_t}>t\).

## Exact first-crossing tilt and sharp frequency rarity

Let \(\rho>1\) solve \(\rho^2+\rho^3=3\), and put \(q=\rho^3/3\). Under the product law making \(a=2\) have probability \(q\) and \(a=1\) probability \(1-q\), a first-crossing word has probability \(3^{-n}\rho^{C_n}\). Consequently the actual Haar word conditioned on \(T>t\) is exactly the product-law stopped word reweighted by \(\rho^{-(C_n-t)}\) and normalized. The overshoot takes just the values \(1,2,3\), so its density ratio is bounded uniformly in \(t\). In particular the number of long steps divided by \(N_t\) tends in probability to \(q\simeq0.54014\). The typical log real multiplier per tick is
\[
 \frac{(1+q)\log 2-\log 3}{2+q}\simeq-0.012232 .
\]
It is strictly negative; indeed \(\rho<19/16\) implies \(q<4/7\), whereas \((3/2)^7>2^4\) gives \(\gamma=\log_2(3/2)>4/7\).

For a precise rare-event estimate, let \(x\in(q,1)\) be fixed, \(H(x)=-x\log x-(1-x)\log(1-x)\), and
\[
 J(x)=\frac{\log3-H(x)}{2+x}=\log\rho+
        \frac{D(x\|q)}{2+x},
\]
where \(D\) is binary relative entropy. Then
\[
 \Pr_\mathrm{Haar}\!\left(T>t,\ \frac{\#\{a_i=2:i\le N_t\}}{N_t}\ge x\right)
   =\Theta_x\big(t^{-1/2} e^{-tJ(x)}\big).
\]
This includes a sharp power of \(t\), though the lattice prefactor need not be constant. For a noncontracting real multiplier take \(x=\gamma\). Its **conditional** frequency among survivors costs an additional \(t^{-1/2}\exp[-(0.00157449\ldots)t]\) up to bounded multiplicative factors, relative to Cauchy's Haar tail. This is not an arithmetic large-deviation law for fixed integer starts.

To prove the estimate, for overshoot \(r\in\{1,2,3\}\) and number \(n\) of steps, the number \(h\) of long steps is forced by \(2n+h=t+r\). At \(r=1,2\), either final step is allowed, giving \(\binom n h\) words; at \(r=3\), the final step must be long, giving \(\binom{n-1}{h-1}\). Each word has mass \(3^{-n}\). Frequencies near any fixed interior \(x\) are spaced by order \(1/t\), and Stirling gives the prefactor \(t^{-1/2}\) there. The displayed entropy identity follows by expanding \(D\), since \(\log q=3\log\rho-\log3\) and \(\log(1-q)=2\log\rho-\log3\). By convexity of \(D(\cdot\|q)\), \(J\) is strictly increasing with positive derivative for \(x>q\). The near-threshold terms therefore sum as a geometric majorant, and frequencies bounded away from \(x\) are exponentially smaller (including at \(1\)). For a lower bound use \(r=1\), \(n=\lfloor(t+1)/(2+x)\rfloor\), giving a permitted frequency \(x+O(1/t)\).

## Infinite positive paths require a summable, not just nonnegative, excess

For a branch word define \(A_n=\sum_{j\le n} a_j\), \(h_n=A_n-n\), and \(D_n=h_n-\gamma n\). Inverting the affine maps gives the *exact* real identity
\[
 y_0=\frac{3^n}{2^{A_n}}y_n+
           \sum_{j=1}^{n}\frac{3^{j-1}}{2^{A_j}}.
\]
For every infinite positive real trajectory in these prescribed branches the finite sums are bounded by \(y_0\). Hence necessarily \(\sum_{j\ge1}2^{-D_j}<\infty\), in particular \(D_j\to+\infty\). Unlike a final-frequency condition this excludes, for example, trajectories that repeatedly return to bounded excess above the critical slope, even if their limiting long frequency equals \(\gamma\). Conversely if the series converges, its third is the least positive real initial value for that infinite prescribed affine word: at equality the remaining strictly positive tail supplies \(y_n\) for every finite \(n\). This real condition does not enforce that \(y_0\) is the \(3\)-adic code point or an integer. The same series always converges in \(\mathbb Q_3\), where it is the unique point in the nested residue cylinders. Positivity and residue compatibility are separate tests.

The set of \(3\)-adic codes with this summability has dimension \(s=H(\gamma)/\log3\), but **zero \(s\)-dimensional Hausdorff measure**. For the zero-measure statement use the Bernoulli-\(\gamma\) measure on branch codes. The probability of a cylinder of length \(n\) with excess \(D_n\) equals \(3^{-sn}e^{\eta D_n}\), where \(\eta=\log(\gamma/(1-\gamma))>0\). Cover every divergent-excess code by its first cylinder after any chosen initial depth with \(D_n\ge K\). Those cylinders are prefix-free, so their total \(s\)-cost is at most \(e^{-\eta K}\). Then let \(K\to\infty\) and the initial depth tend to infinity. For the dimension lower bound, Bernoulli-\(x\) codes with any \(x>\gamma\) have eventually linear positive excess and hence summability, and typical cylinders have log mass \(-nH(x)+o(n)\), giving dimension \(H(x)/\log3\) by the mass distribution bound. Let \(x\) decrease to \(\gamma\). This distinguishes the critical Hausdorff **measure** from dimension; it is no all-budget termination claim.

The direct first-crossing enumeration below independently checks its binomial formula against the scalar clock recurrence through \(t=1000\), and reports the conditional numerical frequency.

~~~js
let lo=1,hi=2;for(let i=0;i<60;i++){const m=(lo+hi)/2;if(m*m+m**3<3)lo=m;else hi=m;}
const rho=(lo+hi)/2,q=rho**3/3,gamma=Math.log2(1.5);
const H=x=>-x*Math.log(x)-(1-x)*Math.log1p(-x);
function first(t){
 let Z=0,frequency=0,contractCompatible=0,over=[0,0,0];
 function bin(n,k){if(k<0||k>n)return 0;let b=1;k=Math.min(k,n-k);for(let i=1;i<=k;i++)b*= (n-k+i)/i;return b;}
 for(let n=Math.floor(t/3);n<=Math.floor(t/2)+1;n++)if(n>0){
  for(let r=1;r<=3;r++){
   const h=t+r-2*n;
   if(h<0||h>n)continue;
   const mass=(bin(n-1,h-1)+(r<=2?bin(n-1,h):0))*3**(-n);
   Z+=mass;over[r-1]+=mass;frequency+=mass*h/n;
   if(h/n>=gamma)contractCompatible+=mass;
  }
 }
 return {t,Z,frequency:frequency/Z,overshoots:over.map(x=>x/Z),rate:-Math.log(contractCompatible)/t};
}
const tail=[1,1,1];
for(let t=0;t<=1000;t++){
 const direct=first(t);
 const rec=(tail[t+1]+tail[t])/3;
 tail.push(rec);
 if(Math.abs(rec/direct.Z-1)>1e-10)throw Error("crossing recurrence");
}
text({rho,q,gamma,rate:(Math.log(3)-H(gamma))/(2+gamma),at1000:first(1000)});
~~~
