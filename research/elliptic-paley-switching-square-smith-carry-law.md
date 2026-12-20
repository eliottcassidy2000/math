# A two-anchor Paley switching table of elliptic traces has square Smith factors

**Result.** Fix an odd field size \(q=p^f\). Put \(a=(p-1)/2\). There is a \((q-1)\)-square integer matrix whose off-diagonal entries are marked elliptic Frobenius traces up to a single common sign, whose diagonal is fixed by the two anchors, and whose entire Smith multiplicity polynomial is
\[
 \sum_{k=0}^{f} m_k z^k =
 \operatorname{tr}\left(\begin{pmatrix}a+1&az\\ a&(a+1)z\end{pmatrix}^{f}\right)-2z^f .
\]
Here \(m_k\) is the number of integral factors \(p^{2k}\). In particular **no odd valuation occurs**. For \(q\equiv3\bmod4\) the entries come directly from one marked Paley tournament. For the other odd fields they come from its symmetric signed-graph counterpart. This extends the [affine Gram pencil](https://github.com/eliottcassidy2000/math/commit/9ab0a72df16aed97d44fcf6ef2cd18d2b1799412): instead of the real spectrum of one pencil, it reads all integral comparison factors of a two-anchor projective table.

## 1. Switching and the trace table

Use the quadratic character \(\chi(0)=0\), \(\epsilon=\chi(-1)\), and representatives \(v_x=(1,x)\), \(v_\infty=(0,1)\) on \(\mathbb P^1(\mathbb F_q)\). Let \(C_{rx}=\chi(\det(v_r,v_x))\). It is a tournament sign matrix when \(\epsilon=-1\). Rescaling a representative changes its corresponding row and column by the same sign, exactly a switch at that vertex. A common linear transformation multiplies all entries by \(\chi\) of its determinant, which cancels in a product of four.

For marked anchors \(A,B\) and \(c,d\) on the remaining \(q-1\) vertices, put \(M_{cd}=\sum_x C_{Ax}C_{Bx}C_{cx}C_{dx}\), summing on the whole projective line. This is the difference of the two parity populations for four arcs to a fifth vertex. A switch at the fifth vertex cancels; switches at the marks multiply the matrix by an overall sign and a diagonal sign conjugation. Consequently its Smith form is a switching invariant of the anchored table. Use projective coordinates \(A=\infty,B=0\). Then
\[
 M_{cd}=\epsilon\sum_x\chi(x(x-c)(x-d)).
\]
For \(c\ne d\) the right side equals \(-\epsilon a_q(E_{cd})\), where \(E_{cd}:y^2=x(x-c)(x-d)\), by the fiber count \(1+\chi\) and the unique point at infinity. On the diagonal it is \(-\chi(c)\). This keeps the missing diagonal when composing tables; it is not a fictitious trace of a smooth elliptic curve. For example at \(q=27\) the table is \(26\times26\) and the Smith profile is \(1^8,9^6,81^6,729^6\), with superscripts denoting multiplicities.

Write \(K=C|_{\mathbb F_q^\times\times\mathbb F_q^\times}\) and \(D_{xx}=\chi(x)\). Then \(M=\epsilon K D K^{\mathsf T}\). The two character identities \(\sum_x\chi(x-r)=0\) and \(\sum_x\chi((x-r)(x-s))=-1\) for \(r\ne s\) give \(CC^{\mathsf T}=qI\), since the missing infinity term supplies \(+1\). For the second identity substitute \((x-r)/(x-s)\), which omits 1. Hence \(K^{\mathsf T}K=KK^{\mathsf T}=qI-uu^{\mathsf T}-vv^{\mathsf T}\) with \(u=1\), \(v=(\chi(c))_c\). Here \(u,v\) are orthogonal with squared norm \(q-1\), and \(D\) swaps them. In particular
\[
 M^2=q^2I-(q+1)(uu^{\mathsf T}+vv^{\mathsf T}),\qquad |\det M|=q^{q-3}.
\]
This excludes every Smith prime other than \(p\), but does not give the multiplicities at \(p\).

## 2. Integral diagonalization with a multiplicative frame

Work in the integers of the unramified extension of \(\mathbb Q_p\) with residue field \(\mathbb F_q\). It has uniformizer \(p\), so extending scalars does not alter the Smith valuations. Let \(\omega\) be the Teichmüller character and write \(H_{cx}=\chi(x/c-1)\). Thus \(K=DH\). For \(e_\psi(x)=\psi(x)\), the multiplicative Fourier basis is integrally invertible because \(q-1\) is a unit. With \(J'_\psi=\sum_{z\ne0}\chi(z-1)\psi(z)\), one has
\[
 H e_\psi=J'_\psi e_\psi,\quad H^{\mathsf T}e_\psi=J'_{\psi^{-1}}e_\psi,\quad D e_\psi=e_{\chi\psi}.
\]
The matrix \(M\) therefore sends \(e_\psi\) to \(\epsilon J'_{\chi\psi^{-1}}J'_\psi e_{\chi\psi}\). Its Smith factors over the unramified integers come from the valuations of these products, not from its real eigenvalues.

Let \(N=q-1,\ h=N/2,\ \psi=\omega^{-j}\) with \(0\le j<N\), and \(j'=(h-j)\bmod N\) in the same range. For \(j=0,h\) both Jacobi sums are units: the sum with trivial character is \(-\epsilon\) and the one with quadratic character is \(-1\). For all other \(j\), use the [Stickelberger Jacobi-sum digit formula](https://kconrad.math.uconn.edu/articles/jacobistick.pdf): the valuation of \(J(\omega^{-i},\omega^{-h})\) is \((s(i)+s(h)-s((i+h)\bmod N))/(p-1)\), where \(s\) is the base-\(p\) digit sum. Multiplying by \(\epsilon\) to get \(J'\) changes no valuation. Since \(j+h\equiv-j'\) and \(j'+h\equiv-j\), the two sums have the **same** valuation
\[
 k=\frac{s(j)+s(j')-s(h)}{p-1}.
\]
This also gives zero at both seam characters. Thus the paired comparison squares the valuation.

## 3. Count the carries, without counting the same residue twice

The target \(h\) has \(f\) digits all equal to \(a\). Add the two \(f\)-digit words for \(j,j'\) with a cyclic carry. A digit with incoming carry \(i\) and outgoing carry \(o\) must have input digits summing to \(a+po-i\). The counts for \((i,o)=(0,0),(0,1),(1,0),(1,1)\) are respectively \(a+1,a,a,a+1\). Mark the outgoing carry with \(z\). Taking the trace of the \(f\)-th matrix power closes the carry. The allowed digit words initially include the all-\((p-1)\) spelling of zero; it occurs paired with \(h\) in either input, both times with all carries equal to 1. Remove exactly \(2z^f\). Every other pair has a unique carry cycle: its integer sum equals \(h\) or \(h+N\), fixing the wrap bit. Summing the digit equations gives \(s(j)+s(j')-s(h)=(p-1)k\), completing the formula.

At \(p=3\) the two carry states have transition multiplicities \(2,1,1,2\); the \(q=27\) instance is therefore a three-digit, two-state calculation, not a numerical analogy. At prime field size the only factors are \(1\), with multiplicity \((p+1)/2\), and \(p^2\), with multiplicity \((p-3)/2\). The mod-\(p\) rank at general \(q\) is \(((p+1)/2)^f\). The highest-factor multiplicity is two less than this, precisely the two discarded wraps.

## Archive and BSD scope

The [oriented two-graph / conference-matrix work](https://github.com/eliottcassidy2000/math/commit/ba055ad148b1db5fc568a0d819f9743039840bf0) supplies the switching quotient; the [marked K4 Walsh read](https://github.com/eliottcassidy2000/math/commit/98ec9f79cd6d79d7776e3a4e8c3b5cf781670f4c) supplies the integer lift of arc parity; the [open-leg Smith transport](https://github.com/eliottcassidy2000/math/commit/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7) suggests pricing both legs before retaining their common carry. Here the two legs can be transported in one Fourier frame and their exact charges agree. The pair \((j,j')\) lies in the two-slice digit-box of sums \(h\) and \(h+N\), so the Ferrers-style decomposition must keep the shared wrap mark, not merely the individual digit multisets. At \(q=27\), this gives a carry law in the same field as the Paley-chart work, without claiming the additive-chart multipliers and the multiplicative Fourier modes are the same invariant.

The [BSD rank manuscript](https://github.com/openai/math/blob/main/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex) uses weighted prime-power data and then compares global intersection and height terms. This table captures exact local data and its integral coupling for split branch configurations, not that global comparison. Its Smith factors are comparison factors of a family, not Tate thickness, a Selmer group, a rank, or a BSD regulator.

## Integer replay

The script independently forms each trace board over the indicated finite field and calculates Smith valuations by minimal-valuation modular elimination, then checks the digit formula. Cases: \(q=3,5,7,19,9,25,49,27\). It also verifies the displayed square identity entrywise.

```js

function replay(){
const out=[];
for (const [p,f,g] of [[3,1,[0]],[5,1,[0]],[7,1,[0]],[19,1,[0]],[3,2,[1,0]],[5,2,[-2,0]],[7,2,[1,0]],[3,3,[-1,-1,0]]]){
 const q=p**f, n=q-1, h=n/2, mod=(a)=>(a%p+p)%p;
 const digits=(a)=>Array.from({length:f},(_,i)=>Math.floor(a/p**i)%p);
 const enc=a=>a.reduce((s,x,i)=>s+mod(x)*p**i,0);
 const sub=(a,b)=>enc(digits(a).map((x,i)=>x-digits(b)[i]));
 const mul=(a,b)=>{const u=digits(a),v=digits(b),w=Array(2*f-1).fill(0);for(let i=0;i<f;i++)for(let j=0;j<f;j++)w[i+j]+=u[i]*v[j];for(let k=2*f-2;k>=f;k--)for(let j=0;j<f;j++)w[k-f+j]-=mod(w[k])*g[j];return enc(w.slice(0,f));};
 const F=Array.from({length:q},(_,i)=>i), U=F.slice(1), S=new Set(U.map(x=>mul(x,x)));
 if(S.size!==h) throw Error('field');
 const chi=x=>x===0?0:S.has(x)?1:-1, eps=chi(sub(0,1));
 const M=U.map(c=>U.map(d=>F.reduce((s,x)=>s+eps*chi(x)*chi(sub(x,c))*chi(sub(x,d)),0)));
 const v=U.map(chi), u=U.map(()=>1);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  if(M[i].reduce((s,x,k)=>s+x*M[k][j],0)!==q*q*(i===j)-(q+1)*(u[i]*u[j]+v[i]*v[j])) throw Error('square');
 }
 const m=p**(2*f+1);
 const R=M.map(row=>row.map(x=>(x%m+m)%m)); const val=x=>{if(!x)return 2*f+1;let k=0;while(x%p===0){k++;x/=p;}return k;};
 let found=Array(2*f+1).fill(0),want=found.slice();
 for(let k=0;k<n;k++){
  let bi=k,bj=k;for(let i=k;i<n;i++)for(let j=k;j<n;j++)if(val(R[i][j])<val(R[bi][bj]))[bi,bj]=[i,j];
  [R[bi],R[k]]=[R[k],R[bi]];for(const row of R)[row[bj],row[k]]=[row[k],row[bj]];
  const b=val(R[k][k]), w=p**b;if(b>=found.length)throw Error('rank');found[b]++;
  for(let i=k+1;i<n;i++){
   let t=0;while((t*R[k][k]-R[i][k])%m!==0)t++;
   for(let j=k;j<n;j++)R[i][j]=((R[i][j]-t*R[k][j])%m+m)%m;
  }
 }
 const sd=x=>digits(x).reduce((s,t)=>s+t,0);
 for(let j=0;j<n;j++)want[2*(sd(j)+sd((h-j+n)%n)-sd(h))/(p-1)]++;
 if(found.some((x,i)=>x!==want[i]))throw Error('Smith '+q);
 out.push([q,found.filter((_,i)=>i%2===0)]);
}
return out;
}
console.log(replay());
```
