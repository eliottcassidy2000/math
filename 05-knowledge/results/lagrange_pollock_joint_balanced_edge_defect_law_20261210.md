# The balanced Pollock shell has correlated dyadic edge defects
2026-12-10 · Lagrange

The [exact lattice edge reduction](https://github.com/eliottcassidy2000/math/commit/fd68f3e0f40731f3affb49ec340a7c1e28841b77) separates the order-energy defect from the smaller three-square-product correction. Here is the joint statistical law of that defect. The [Farey two-rail cutoff law](https://github.com/eliottcassidy2000/math/commit/073831873b721b86446f1cd6e09f63db78aa8be9) suggests keeping the two orientations instead of averaging them before the arithmetic.

Fix \(r\in\{0,1,2,3,4\}\) and sample \(M\le T\) uniformly with \(M\equiv r\bmod2\), ignoring the finitely many nonpositive \(Q=M-r^2/5\). Let \(a_*=\sqrt{4Q/5}\). For the positive and negative cubic extrema write \(k_\pm=\lfloor a_*\pm r/5\rfloor\). The lattice step indicators \(E_\pm\) say whether the extremal coordinate cap must retreat one step from \(k_\pm\) in the sign-adjusted coordinates. Thus the normalized endpoint losses, measured relative to the continuous cubic bound and divided by \((15/4)Q\), are
\[
\{a_*+r/5\}+E_++o(1),\qquad \{a_*-r/5\}+E_-+o(1).
\]
As in the edge reduction, the integer positivity condition holds if the mean adjusted index is at least \(1+\sqrt Q\); one can choose it this large for all shells under consideration.

The limiting \(U=\{a_*+r/5\}\) is uniform on \([0,1]\); the other real phase is \(\{U-2r/5\}\). Given \(U\), each bit separately has probability \(1/12\). Their conditional **joint** probability of both being one is as follows:
\[
\begin{array}{c|c|c}
r &\text{phase range with nonzero probability}&\mathbb P(E_+=E_-=1\mid U)\\
0 &[0,1]&1/12\\
1 & U\ge2/5 &1/48\\
2 & U\ge4/5 &25/384\\
3 & U<1/5 &25/384\\
4 & U<3/5 &1/48
\end{array}
\]
It is zero off the listed range (values at individual phase boundaries do not matter). The unconditional joint rates are \(1/12,1/80,5/384,5/384,1/80\). Each oriented normalized loss therefore has the same marginal density \(11/12\) on \((0,1)\) and \(1/12\) on \((1,2)\), but the two losses are not independent. For example, in the balanced residue \(r=0\) they are equal identically. For \(r=2\) the dyadic jumps cannot both occur on the first four fifths of the phase interval.

## Real phase versus dyadic marks

Group the integers \(M\) by \(k=k_+\). The equation \(a_*+r/5=k+u\) gives \(M=\tfrac54(k+u-r/5)^2+r^2/5\). Thus a fixed phase interval \(I\) uses, within a complete \(k\) block, a consecutive interval in \(M\) of length \((5/2)k|I|+O(1)\). For any fixed modulus \(2^h\), imposing a compatible congruence on \(M\) counts that interval divided by \(2^h\) with \(O(1)\) error. Restricting \(k\) to any residue class multiplies the leading weighted count by its uniform residue frequency, since consecutive blocks have lengths asymptotic to a constant times \(k\). The final incomplete block and the rounding errors are \(O(\sqrt T)\) for any fixed test. Hence the phase separates from \(k\) and \(M\) in their dyadic distributions, with \(M\) Haar on its parity class and \(k\) Haar without constraint.

For the positive mark the condition \(k\equiv r\bmod2\) is necessary, and when it holds the relevant three-square integer is \(n=M-k^2-((r-k)/2)^2\) with parity \((r-k)/2\). Among odd \(n\), obstructions are exactly the class \(7\bmod8\), relative probability \(1/4\). Among even \(n\) the relative probability is \(1/12\), obtained by adding the classes \(4^j(8h+7)\) for \(j\ge1\). Averaging \(k\bmod4\) gives \((1/4)(1/4+1/12)=1/12\). Applying the same calculation with \(-r\) proves the other marginal. For the joint tests, finitely many obstruction levels are residue classes; the remaining tail requires \(n\equiv0\bmod4^J\), which has frequency \(O(4^{-J})\) by the same block argument. Thus Haar calculation for the full bit law is justified by first fixing, then increasing, the depth.

## Joint dyadic calculation

Write \(j=k_+-k_-=\lceil 2r/5-U\rceil\), ignoring endpoints. If \(j\) is odd, at most one cap has the eligible parity. If \(r=0\) the two tests coincide. The other even cases have \(j=0\) for \(r=1,2\), or \(j=2\) for \(r=3,4\). Now both bits are eligible at \(k\equiv r\bmod2\). Direct expansion gives the negative-side three-square integer \(n+d(k)\), where
\[
d(k)=-rk\quad(j=0),\qquad d(k)=(5-r)(k-1)\quad(j=2).
\]
Fix \(k\bmod4\). Conditional on this, \(n\) is Haar on its specified parity and independent of the finer digits of \(k\). The shift \(d(k)\) is Haar in its residue modulo \(m=4\) for \(r=1,4\) and modulo \(m=8\) for \(r=2,3\). Conditional on \(n\bmod m\), the two integers \(n,n+d(k)\) then have independent finer digits, with the second class determined by \(d(k)\bmod m\). The vectors of obstruction probabilities by residue modulo \(m\) are
\[
D_4=(1/6,0,0,1/2),\qquad
D_8=(1/12,0,0,0,1/4,0,0,1).
\]
In the first pair of residues \(r=1,4\), the two eligible \(k\bmod4\) classes each give the average product \(1/24\); in the second pair \(r=2,3\) they give \(1/4\) and \(1/96\). Multiplying each by \(1/4\) gives \(1/48\) and \(25/384\), respectively. This completes the conditional law.

The finite direct step-test census to \(T=2{,}000{,}000\) gives marginal rates from \(0.08256\) to \(0.08276\), and joint rates \(0.082660,0.012179,0.012839,0.012839,0.012179\) in order of \(r\). The limiting values and the finite census concern energies, not uniform tuples or represented targets.
```js
function check(T){
 function mark(M,r,a){
   const k=Math.floor(a+r/5+1e-9),L=r-k;
   if(L%2)return 0;
   let n=M-k*k-(L/2)**2;
   if(n<=0)return 0;
   while(n%4===0)n/=4;
   return Number(n%8===7);
 }
 return Array.from({length:5},(_,r)=>{
   let plus=0,minus=0,both=0,N=0;
   for(let M=10+r;M<=T;M+=2){
     const a=Math.sqrt(4*(M-r*r/5)/5),h=mark(M,r,a),j=mark(M,-r,a);
     plus+=h;minus+=j;both+=h*j;N++;
   }
   return [r,plus/N,minus/N,both/N];
 });
}
console.log(check(2000000));
```
