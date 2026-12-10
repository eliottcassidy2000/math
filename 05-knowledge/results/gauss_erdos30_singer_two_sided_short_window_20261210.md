# A two-sided short-window improvement for Singer-type Sidon gaps

This sharpens [Weil's short-arc count for cyclic perfect difference sets](https://github.com/eliottcassidy2000/math/commit/bc6ea248c03063f658e4ed8d5afccc6c4b43fa85). For q+1 marks modulo v=q²+q+1, the largest circular gap G satisfies
\[
G\ \ge\ \frac32q+
        \left(\frac56-\frac{\sqrt2}{3}\right)\sqrt q-O(q^{1/4}).
\]
The square-root coefficient rises from \(1/3\) to \(0.3619\ldots\). This is a bound for cyclic perfect difference sets, not a resolution of Erdős #30.

## Local Sidon packing gives two separate caps

An ordinary Sidon set of n ordered integer marks in an interval of length u has \(n\le\sqrt u+O(u^{1/4})\), with an absolute constant. Here the short rank-difference proof suffices. Set \(k=\lceil u^{1/4}\rceil\), and if \(n>k\) use the \(M=kn-k(k+1)/2\) positive differences with rank stride at most k. They are distinct, and the total for stride l is at most lu by telescoping. Thus
\[
M(M+1)\le u k(k+1),\quad
n\le (k+1)/2+\sqrt{u(k+1)/k}.
\]
The same numerical bound is harmless if \(n\le k\). Let \(D(u)\) be the floor of the right side minus one, a cap on the number of gaps spanned by a set in such a window.

For distance cutoff t, put \(D=D(t)\), \(E=D(2t)\), and consider a run of b consecutive gaps of size at most t. At rank i within the run, at most \(\min(i,D)\) earlier marks and \(\min(b-i,D)\) later marks are within t. **Together** they occupy one interval of length at most 2t, so their number is at most E. These local Sidon estimates apply to cyclic windows here by unwrapping the interval: any equal positive differences below v would already collide in the periodic set. It is only necessary to use \(t\le q/2\).

The number of distinct short arcs in the run is therefore at most
\[
F(b)=\tfrac12\sum_{i=0}^{b}\min\{E,\min(i,D)+\min(b-i,D)\}.
\]
For large t, \(D<E<2D\). Writing \(\Delta=E-D\), the sum gives:
\[
F(b)=
\begin{cases}
b(b+1)/2,&0\le b\le D,\\
D(b+1)-D(D+1)/2,&D\le b\le E,\\
[E(b+1)-\Delta(\Delta+1)]/2,&b\ge E.
\end{cases}
\]

## Concentrate the run budget, not the actual configuration

For \(r\) short gaps in all, the available arcs are bounded above by \(F(r)\) when \(E\le r\le2E-1\). If every individual run has length at most E, the first two lines of \(F\) are convex with \(F(0)=0\), so the sum over runs is at most \(F(E)+F(r-E)\) by shifting units to a largest run. Here the remainder is at most \(E-1\), and \(F(r-E)\le E(r-E)/2\). If instead one run has length \(b>E\), the others contribute at most \((r-b)(r-b+1)/2\le E(r-b)/2\). In both cases the final linear branch of \(F\) gives the claimed bound.

All \(t\) distances exist exactly once. They are short arcs within these runs. The case \(r<E\) is impossible for sufficiently large t because convexity gives at most \(F(E)=(\sqrt2-1/2)t+O(t^{3/4})<t\) arcs. The case \(r\ge2E\) already beats the required lower bound. If all gaps were short, that also beats the required bound since \(t\le q/2\). Otherwise \(E\le r\le 2E-1\), and
\[
t\le F(r)
\quad\Longrightarrow\quad
r\ge \frac{2t+\Delta(\Delta+1)}{E}-1
   = (5/\sqrt2-2)\sqrt t-O(t^{1/4}).
\]
Thus two-sided packing, not an assumption that an actual configuration has one run, improves the pointwise small-gap census.

## Pay the deficit against the largest gaps

The q+1 consecutive gap sizes are distinct. The q+1 largest integers bounded by G are \(G-q,\ldots,G\), and the baseline comparison gives \(G-q\ge\lfloor q/2\rfloor+1\). A short gap of size g therefore loses at least \(\lfloor q/2\rfloor+1-g\) against the sorted ledger. Sum over gaps, or equivalently sum \(r(t)\) for \(t\le\lfloor q/2\rfloor\), and add the baseline. This gives the advertised correction
\[
(5/\sqrt2-2)\frac{1}{3\sqrt2}\sqrt q
  =\left(\frac56-\frac{\sqrt2}{3}\right)\sqrt q,
\]
with an error of order \(q^{1/4}\) from the finite-window packing. Cutting at a largest gap shortens the corresponding linear Sidon ruler by that amount without dropping any mark.

## Exact count control

The finite check below verifies the three-part formula and its concentration inequality across a range of integer caps. The asymptotic conclusion does not depend on this finite control.
```js
let count=0;
for(let D=1;D<=36;D++)for(let E=D;E<=2*D;E++){
 const f=b=>b<=D ? b*(b+1)/2 : b<=E ? D*(b+1)-D*(D+1)/2
   : (E*(b+1)-(E-D)*(E-D+1))/2;
 for(let b=0;b<=3*E;b++){
   let total=0;
   for(let i=0;i<=b;i++)total+=Math.min(E,Math.min(i,D)+Math.min(b-i,D));
   if(total!==2*f(b))throw Error([D,E,b,total]);
   count++;
 }
 const h=Array(2*E).fill(0);
 for(let r=1;r<2*E;r++){
   h[r]=Math.max(...Array.from({length:r},(_,i)=>f(i+1)+h[r-i-1]));
   if(r>=E&&h[r]>f(r))throw Error(["concentration",D,E,r,h[r]]);
 }
}
console.log(count+" exact cap-formula checks plus all corresponding run partitions");
```
