# A three-state calculation prices Rule 30's zero-run leakage

The [right-boundary leakage bound](cauchy_rule30_zero_run_boundary_capacity_20261211.md) says a prescribed center prefix with zero-run lengths \(\ell_j\) can come from at most \(\prod_j(\ell_j+1)\) left prefixes when the right tape is unrestricted. Instead of estimating the number of slowly switching center words and their maximum leakage separately, sum this weight exactly at the exponential scale. The resulting prefix count proves a positive left-edit cost on a fair tape for **every limiting switch density below \(\rho_*\approx0.213989261\)**, even if all right sites can be rewritten. This threshold is for the weighted upper-counting model, not proved optimal for the cellular automaton.

## The weighted entropy curve

For a binary word \(c\) of length \(n\), write \(s(c)\) for its number of switches and \(W(c)=\prod_{\text{zero runs}}(\ell+1)\). A decoration of each zero run chooses where its right-neighbor trace turns from off to on. Encode the decorated letters as off zero, on zero, and one. A zero cannot change from on to off unless there is an intervening one, and a fresh zero run may begin in either state. Hence the partition sum \(\sum_c W(c) z^{s(c)}\) is exactly the path count with transition matrix
\[
T(z)=\begin{pmatrix}1&1&z\\0&1&z\\z&z&1\end{pmatrix}
\]
and all three initial and final states allowed. Adding the terminal center bit in the leakage statement changes counts by at most a factor two and the switch cap by at most one; neither affects the exponent.

For \(z>0\) the Perron root is \(1+x\) where \(x\) is the positive root of \(x^3=z^2(2x+1)\). The exact counting exponent for switch cap \(\rho\) is
\[
\Gamma(\rho)=\lim_{n\to\infty}\frac1n\log_2\sum_{s(c)\le\rho n}W(c)
=\inf_{0<z\le1}\{\log_2(1+x(z))-\rho\log_2 z\}.
\]
The upper bound follows by tilting the partition sum with \(z\le1\). For the lower bound use the finite Markov chain with transition probabilities \(T_{ij}(z) v_j/((1+x)v_i)\), where \(v\) is the positive right Perron vector. With a stationary start, a path with \(s\) switches has probability within fixed positive factors of \(z^s(1+x)^{1-n}\). Its mean asymptotic switch fraction, by Perron differentiation, is
\[
\rho(x)=\frac{2x(2x+1)}{(1+x)(4x+3)},\qquad z(x)=\sqrt{x^3/(2x+1)} .
\]
This increases continuously from zero to \(\rho(\varphi)\) as \(z\) increases to one; the displayed rational derivative expression also shows it is strictly increasing. The law of large numbers for the tilted chain gives the matching exponent by choosing an actual switch fraction just below \(\rho\) and taking a limit. For \(\rho\ge\rho(\varphi)\) the minimum is at \(z=1\). At \(\rho=0\) the sum is polynomial, in agreement with the zero-tilt limit.

On \(0<z<1\) the equation \(\Gamma(\rho)=1\) has a unique solution: the derivative with respect to the cap at its optimum is \(-\log_2 z>0\), and \(\Gamma\) rises from zero to \(2\log_2\varphi>1\) (\(\varphi\) is the golden ratio). Substitution gives \(x_*\simeq0.379023505\), \(\rho_*=\rho(x_*)\simeq0.213989261\).

## Consequence for edits, including an exact benchmark

A center trace with upper switch density \(\rho<\rho_*\), even under arbitrary right edits, has left candidate prefixes contained eventually in a family of size at most \(2^{(\Gamma(\rho+\epsilon)+o(1))n}\) for each \(\epsilon>0\). Against the original fair left tape, the union bound on Hamming balls and Borel–Cantelli as in the leakage note give, almost surely and simultaneously over all targets and replacement tapes, a **lower left edit density**
\[
H^{-1}\bigl(1-\Gamma(\rho)\bigr),
\]
where \(H\) is bit entropy. The upper edit density is at most one minus the same number. To make the assertion simultaneous, first take rational caps above the desired switch fraction and rational Hamming radii with strict entropy gap, then take their countable intersection and use continuity. No actual realizability of the decorated paths is used.

For an integer-checkable example rather than relying on a numerical root, take \(\rho=21/100\), \(x=3/8\) and \(z^2=27/896\). The exponent is bounded above by \(\log_2(11/8)-(21/200)\log_2(27/896)<1\), with exact inequality \(11^{200}896^{21}<16^{200}27^{21}\). This yields left edit density at least about \(0.0008660\) at switch fraction \(0.21\), uniformly over all right changes. The small number is an explicit positive obstruction, not a tight edit estimate.

## Replay

~~~js
if(!(11n**200n*896n**21n<16n**200n*27n**21n))throw Error("exact bound");
for(let n=1;n<=12;n++){
 const f=Array(n).fill(0);let a=[1],b=[1],c=[1];
 for(let j=1;j<n;j++){
  const A=Array(n).fill(0),B=A.slice(),C=A.slice();
  for(let k=0;k<=j;k++){A[k]=(a[k]||0)+(c[k-1]||0);
   B[k]=(a[k]||0)+(b[k]||0)+(c[k-1]||0);
   C[k]=(c[k]||0)+(a[k-1]||0)+(b[k-1]||0);}
  [a,b,c]=[A,B,C];
 }
 for(let w=0;w<1<<n;w++){
  let W=1,k=0,l=0;
  for(let j=0;j<=n;j++){
   if(j<n&&j&&((w>>j)^(w>>(j-1)))&1)k++;
   if(j<n&&!(w>>j&1))l++;else if(l){W*=l+1;l=0;}
  }
  f[k]+=W;
 }
 if(n===1){if(f[0]!==3)throw Error("first state");}
 else if(f.some((x,k)=>x!==a[k]+b[k]+c[k]))throw Error([n,f]);
}
~~~
