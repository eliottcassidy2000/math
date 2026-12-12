# Every-prefix Pascal minimization gives the exact constant-drive delay at any width

**Proved.** In a one-sided Gilbreath strip of width \(F\) with height \(M\ge2\) on its leftmost site and an arbitrary binary interior, drive the right boundary by a constant 1. The all-zero initial interior maximizes the time to binary entry **for every \(F,M\)**. Put \(m=F-1\). Write \(\mathrm{dep}_m(u)\) for the binary integer obtained by depositing the bits of \(u\), least significant first, in the zero-bit positions of \(m\), leaving positions where \(m\) is 1 empty. Then the exact worst entry time is
\[
 1+m+\mathrm{dep}_m(M-2).
\]
For dyadic \(F\) this is \((M-1)F\), as in the [dyadic constant-drive example](https://github.com/eliottcassidy2000/math/commit/ea6edded7d33b78a25a3f29f084de1d4da3b78b3). For \(F=9,M=20\) it is 43, versus the general width-times-height bound 171. This is neither the minimax over freely chosen drives nor a result on the actual prime sequence.

## A prefix-minimum theorem for binary Pascal matrices

Write \(P_Q\) for the binary Pascal matrix of order \(Q=2^s\), with \((r,j)\)-entry 1 iff the bits of \(j\) form a subset of those of \(r\). An input vector \(\epsilon\) whose highest nonzero index is \(m<Q\) has
\[
 \mathrm{wt}\bigl((P_Q\epsilon)_{[0,n)}\bigr)
 \ \ge\ \#\{r<n:r\mathbin{\&}m=m\}
 \quad(0\le n\le Q).
\]
Equality holds at every prefix for the sole-tap vector \(e_m\). This is an integer Hamming-weight comparison, not just a rank or parity assertion.

Induct on the dyadic size with \(B=Q/2\). The multiplication table is the Lucas block decomposition
\[
 P_Q=\begin{pmatrix}P_B&0\\P_B&P_B\end{pmatrix}.
\]
If \(m<B\), the output is two copies of the same shorter output and the result follows by induction. If \(m\ge B\), split the coefficient word into low and high halves, and let their shorter transforms be \(u\) and \(v\). The output halves are \(u,u+v\). For a prefix crossing the midpoint at \(B+k\),
\[
 \mathrm{wt}(u)+\mathrm{wt}((u+v)_{[0,k)})
 \ \ge\ \mathrm{wt}(v_{[0,k)}).
\]
This is the coordinatewise binary Hamming triangle inequality, with nonnegative unused weight on \(u\). Now \(v\) has highest active tap \(m-B\), and induction proves the bound. A prefix before the midpoint has required minimum zero. Taking \(u=0\) and the highest tap in \(v\) alone attains every minimum. Repetition extends the result to all prefixes of the infinite sample trace.

In a full block the minimum weight is \(2^{s-\operatorname{popcount}(m)}\). The number of coefficient words attaining that full-block minimum is
\[
 2^{\sum_{j:\,m_j=1} 2^{j-\operatorname{popcount}(m\bmod 2^j)}}.
\]
Indeed at a high-bit split the Hamming inequality is equality exactly when the support of \(u\) is contained in that of \(v\). For each minimum \(v\) this permits \(2^{\mathrm{wt}(v)}\) choices of \(u\), all realized by the invertible \(P_B\). At a zero-bit split there is just the copy operation. In contrast, the common minimizer at *every prefix* has the exact output of \(e_m\), so invertibility makes it unique.

## Reading the large site

The binary interior stays binary and evolves by adjacent XOR. Let \(r_t\) be the neighbor reading immediately before update \(t\), or the boundary itself if \(F=1\). Successively taking forward differences along the strip gives \(D^{F-1}r=1\), where \(D=I+\text{forward shift}\). Thus
\[
 r_t=\sum_{j=0}^{m}\epsilon_j\binom tj\bmod2,\qquad \epsilon_m=1.
\]
The initial interior selects the first \(m\) Newton coefficients. In particular the all-zero interior gives \(\epsilon_j=0\) for \(j<m\), because the first \(m\) readings are zero and the Pascal transform is triangular. The prefix-minimum theorem proves that no other interior can postpone the required \(M-1\) pulses longer. Each pulse lowers the large site by one while it is still above 1, and the site stays binary thereafter. Under the minimizing trace the pulses occur exactly at the integers whose bit sets contain \(m\). Their increasing list is \(m+\mathrm{dep}_m(u)\) for \(u=0,1,\ldots\). The \((M-1)\)-st pulse is at zero-based time \(m+\mathrm{dep}_m(M-2)\), and acts at the next update.

This is a finite control counterpart to the repo's [size-six integer age seam](./nemenyi_gilbreath_exact_ternary_age_period_sharp_delay_20261212.md) and the [periodic deconvolved drive construction](https://github.com/eliottcassidy2000/math/commit/bcfaefb0123b8b6094dc6761316cbf5423141aee). A binary multiplication-table transform preserves more than the pulse density: its coordinate order identifies the worst crossing time.

## Replay

The replay checks 131,071 coefficient words, 3,143,605 prefix inequalities, and 11,253 literal strips with arbitrary binary interiors.


```js
function wt(x){let n=0;while(x){x&=x-1;n++;}return n;}
function last(m){let n=0;for(let j=0;(1<<j)<=m;j++)if(m&(1<<j))n+=2**(j-wt(m&((1<<j)-1)));return 2**n;}
function when(F,M){
 const m=F-1;let b=M-2,y=m;
 for(let pos=1;b;pos*=2)if(!(m&pos)){if(b&1)y|=pos;b>>>=1;}return y+1;
}
let coeffs=0,steps=0,strip=0;
for(let m=0;m<=16;m++){
 const canon=2**m,Q=2**Math.ceil(Math.log2(m+1));
 const P=Array.from({length:Q},(_,i)=>i),want=P.map(i=>+( (i&m)===m ));
 let minimizers=0;
 for(let q=0;q<canon;q++){
  const b=P.map(i=>i<=m?(q+canon)>>>i&1:0);
  for(let s=1;s<Q;s*=2)for(let i=0;i<Q;i++)if(i&s)b[i]^=b[i-s];
  let w=0,t=0;for(let i=0;i<Q;i++){w+=b[i];t+=want[i];if(w<t)throw Error('prefix');steps++;}
  minimizers+=+(w===t);coeffs++;
 }
 if(minimizers!==last(m))throw Error('count');
}
for(let F=1;F<=10;F++)for(let M=2;M<=12;M++){
 let largest=0,zero=0;
 for(let mask=0;mask<2**(F-1);mask++){
  const a=[M,...Array.from({length:F-1},(_,i)=>mask>>>i&1)];let t=0;
  while(a[0]>1){for(let j=0;j<F;j++)a[j]=Math.abs(a[j]-(a[j+1]??1));t++;}
  largest=Math.max(largest,t);if(!mask)zero=t;strip++;
 }
 if(largest!==when(F,M)||zero!==largest)throw Error('strip');
}
console.log({coeffs,steps,strip});
```
