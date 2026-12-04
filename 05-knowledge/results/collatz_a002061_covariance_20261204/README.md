# The signed Collatz multiplication tables and the two-flank covariance

Two different covariance models, with a shared requirement: use the same branch comparisons across a growing prefix. The first is an actual stationary transfer on odd multiplication tables. The second is read off the two [A002061 tournament cores](../a002061_minimal_tournaments_20261203/PAIRED.md). This connects to the lower-bound issue in the [GRH covariance model](../grh_cyclic_tournament_covariance_20261204/README.md) without making a claim about Collatz convergence or automorphic zeros.

## Center a multiplication table at \(m=4q+\epsilon\)

Let \(\epsilon\in\{1,-1\}\) and use the signed shortcut \(T_\epsilon(q)=q/2\) for \(q\) even and \((3q+\epsilon)/2\) for \(q\) odd. For \(q\ge1\), put \(m=4q+\epsilon\). Since \(3q+\epsilon=m-q\), the shortcut is precisely the least nonnegative representative of
\[
T_\epsilon(q)\equiv (-1)^q2^{-1}q\pmod m.
\]
It is \(q/2\) or \((m-q)/2\), not just a congruence. Thus each odd modulus \(m\ge3\) reads one edge at its own centered address: the \(1\bmod4\) tables give the plus sheet, the \(3\bmod4\) tables the minus sheet. Both choices can also be read as the classical quadratic characters
\[
\epsilon=\left(\frac{-1}{m}\right),\qquad (-1)^q=\left(\frac2m\right).
\]
These are Jacobi symbols, so the color rule works on composites as well. This is compatible with the repository's [mod-8 synthesis](../chanpak_mod8_synthesis_span3_20261115/) and keeps separate the tag on the modulus and the dynamical parity of a vertex.

## One branch bit across the two windows

Fix an odd modulus \(m>1\) and a sign. Over \(\mathbb Z/m\) put \(F_0(x)=x/2\), \(F_1(x)=(3x+\epsilon)/2\), with inverses of 2 taken in the ring. For \(3\nmid m\) these are permutations. The transfer \(P=(U_0+U_1)/2\), where \(U_b f=f\circ F_b\), preserves the uniform distribution. For any observable \(f\), the Toeplitz kernel \(c_n=\langle f,P^n f\rangle,\ c_{-n}=\bar c_n\) is PSD at every depth. In the stationary process driven by fair branch bits, \(c_{j-i}=\mathbb E\,\overline{f(X_i)}f(X_j)\) for \(j\ge i\), so it is a Gram matrix. The same construction works when \(3\mid m\) using a stationary distribution of the finite chain instead of uniform measure. In fact for \(m=3^a b,\ 3\nmid b\), one can take the product of a stationary law modulo \(3^a\) with uniform modulo \(b\): condition on the branch and the first coordinate; the second coordinate is still uniform since its branch map is a permutation.

This transfer is an **exact finite ensemble**, not a claim that a chosen integer sees fair bits. Uniform \(x\) modulo \(2^n m\) gives a uniform initial odd-modulus address independent of the first \(n\) shortcut bits. For each fixed sign the bit word is a bijection from \(x\bmod2^n\): after a word with \(s_j\) odd steps through time \(j\), varying \(x\) by \(2^j\) preserves the previous bits and changes the next state by \(3^{s_j}\), so switches the next bit. This is the finite version of the [Bernstein–Lagarias parity conjugacy](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13). The \(+\) and \(-\) transfer sheets are conjugate by \(x\mapsto-x\). A shared word is compatible with reflected initial addresses, but it need not be the word of the same positive seed on both sheets.

For coprime odd moduli \(b,c\), the actual CRT transfer uses **one bit**, not two:
\[
 P_{bc}-P_b\otimes P_c
 =\tfrac14(U_{0,b}-U_{1,b})\otimes(U_{0,c}-U_{1,c}).
\]
This follows by expanding the two averages. It is the same-slot covariance term erased by independently averaging the two tables. It holds as a linear identity also when one factor is divisible by three.

**Positive covariance does not require a uniform mixing gap.** For \(3\nmid m\), in the normalized uniform norm,
\[
 \|f\|^2-\|P f\|^2=\tfrac14\|U_0 f-U_1 f\|^2.
\]
On mean-zero functions, two steps give
\[
 \|P^2 f\|^2\le(1-\tfrac15\sin^2(\pi/m))\|f\|^2.
\]
Indeed let \(a=\|U_0 f-U_1 f\|\) and \(b=\|U_0 P f-U_1 P f\|\). The first is invariance defect under \(R_1(x)=3x+\epsilon/2\), after substitution. The defect on \(U_0 f\) equals that on \(f\) under \(R_2(x)=3x+\epsilon/4\) and is at most \(b+a\) since \(\|P f-U_0 f\|=a/2\). Comparing the two affine maps gives translation by the unit \(\epsilon/4\), whose defect on mean-zero functions is at least \(2\sin(\pi/m)\|f\|\) by the discrete Fourier basis. The same defect is at most \(2a+b\), so Cauchy–Schwarz and \((a^2+b^2)/4=\|f\|^2-\|P^2 f\|^2\) give the bound.

There is no gap in this two-step norm uniform in \(m\). For large \(m\), use a normalized sine-tapered packet of Fourier frequencies \(4\cdot3^j\) with \(0\le j<K\), \(K=\lfloor\tfrac12\log_3 m\rfloor\). Each \(R_i\) shifts the packet by one Fourier site (including an extra endpoint), up to phases \(1+O(m^{-1/2})\) since the frequencies are multiples of four and small. For coefficients proportional to \(\sin(\pi(j+1)/(K+1))\), the shift difference in norm is \(2\sin(\pi/(2(K+1)))\). Hence \(a\) and the defect under \(R_2\) are \(O(1/\log m)\), as is \(b\) by the same triangle inequality. The two-step norm loss on these mean-zero packets is \(O((\log m)^{-2})\). Nevertheless every covariance matrix above has lower bound zero, at every modulus and depth. This distinguishes a uniform covariance bound from a uniform rate of information loss.

## The two-flank counts give an explicit exponentially negative mode

Write \(H_1(x,y),H_7(x,y)\) for the actual Hamiltonian counts of the two fixed nine-site middle boards plus the apex and the flanks, with even addresses \(x,y\). The earlier formulas on the synchronized line \(y=2x\) give
\[
 \frac{7H_1(x,2x)-H_7(x,2x)}{984}=\delta(x).
\]
The function \(\delta(x)\) vanishes for one-bit even addresses \(x=2^k\), giving the proposed \(A(64\cdot2^k+23)\) and its septuple. Two marked 1 bits at positions \(i+1,j+1\), \(i<j\), give the exact mixed reading at \(x=2^{i+1}+2^{j+1}\):
\[
g(j-i)=2^{j-i-1}+[j-i=1].
\]
Thus the physical counts themselves define a real symmetric Toeplitz matrix \(K_L\) on \(0,\ldots,L\), with off-diagonals \(g(d)\) and any fixed diagonal \(c\). The untouched one-bit rail alone never sees this mixed term.

**Raw scale.** Put \(u_i=2^{-i},v_i=2^i\). Subtract \((uv^{\mathsf T}+vu^{\mathsf T})/2\) from \(K_L\). The remainder has uniformly bounded row sum in absolute value: its positive-distance coefficients are \([d=1]-2^{-d}/2\), and its diagonal is \(c-1\). The rank-two matrix has signed eigenvalues \((u\cdot v\pm\|u\|\|v\|)/2\), where \(u\cdot v=L+1\), \(\|u\|\|v\|=\tfrac43\,2^L(1-4^{-L-1})\). Therefore
\[
 \lambda_{\min}(K_L)=-\tfrac23\,2^L+\tfrac12(L+1)+O_c(1),\qquad
 \lambda_{\max}(K_L)=+\tfrac23\,2^L+\tfrac12(L+1)+O_c(1),
\]
with every other eigenvalue bounded. This is exactly the single growing pair of signed directions in the earlier spectral-inertia model, now witnessed by a real family of tournament path counts. A constant diagonal allowance cannot absorb it.

**Sharp relative scale.** Multiply the reading at distance \(d\) by \(r^d\), leaving the diagonal fixed. A uniform lower bound at all depths exists for \(r\le1/2\), and fails for \(r>1/2\) by the principal minor at \(0,L\). At \(0\le r<1/2\), the least \(c\) making every matrix PSD is
\[
 c_{\min}(r)=2r+\frac{2r}{1+2r}.
\]
With \(s=2r\) the symbol is \(c-\tfrac12+\tfrac12(1-s^2)/(1-2s\cos\theta+s^2)+2r\cos\theta\), monotone in \(\cos\theta\). Sufficiency is integration against squared polynomials; necessity at \(\theta=\pi\) follows by the alternating vector and absolute summability. At \(r=1/2\), the same minimum is \(c=3/2\): the matrix is \((c-\tfrac12)I+\tfrac12J+\tfrac12 A_{\rm path}\). Alternating balanced vectors show sharpness; a concrete Gram model at the threshold is \(z_i=(e_*+e_i+e_{i+1})/\sqrt2\). Equivalently one cyclic tournament suffices per finite prefix: for odd \(m>L+1\) its parity Cayley shift is \(P_m\); take \(v=(e_0+e_1)/\sqrt2+\eta\mathbf1/\sqrt m\), with \(\eta\ge0\) chosen so \(\eta^2+2\eta\sqrt{2/m}=1/2\). The first \(L\) correlations are exactly those of the same threshold matrix. Here \(2^{-d}\) is the ratio of the smaller to the larger bit weight. Dividing out that relative scale makes the covariance coherent; it does not repair the raw Hamiltonian counts.

## A first exact off-rail septuple, and a warning about extending it

The earlier core coefficient table gives on arbitrary even addresses
\[
 H_7-7H_1=3\bigl(711(y-2x)-164(\delta(x)+\delta(y))\bigr).
\]
Thus unequal-address septuples can exist. Write \(y=2x+164t\); this is forced by coprimality of 711 and 164. Since \(0\le\delta(z)\le z\), any solution has \(0\le t\le3x/547\). The first one with \(t>0\), minimizing the positive even left address in these two cores, is \((x,y)=(1790,3908)\), with \((\delta(x),\delta(y))=(890,532)\). It gives **14,331,737,897 and 100,322,165,279** actual Hamiltonian paths, an exact septuple but not a prime lower count or an A002061 claim. The finite replay below checks every smaller allowed \(x,t\).

There is an obstruction to obtaining infinitely many exact pairs just by extending an already matched nonzero low-tail seed \((x,y)\). For fixed positive high blocks \(a,b\), replace the addresses by \(a2^k+x,b2^k+y\). Once the high and low supports are separated by a zero, the two-bit formula gives
\[
 \delta(a2^k+x)=2^ka\,\phi(x)+\delta(x)+\Delta(a),
 \quad \Delta(a)=\delta(a)-[a\text{ odd}],\quad
 \phi(x)=\sum_i \operatorname{bit}_i(x)2^{-i-1}.
\]
The same holds on the right. For infinitely many \(k\), the leading coefficient and constant of the septuple condition must each vanish. As \((x,y)\) is already matched, the constant now forces \(\Delta(a)+\Delta(b)=0\). Consequently both high blocks are powers of two. The leading condition requires \(b/a=(1422+164\phi(x))/(711-164\phi(y))\); for positive even tails this is strictly between 2 and 4, impossible for a ratio of powers of two. This blocks a particular independent extension, not adaptive re-centering or an off-rail infinite family.

## Scope

The Collatz averaged transfer proves covariance positivity by giving a common contraction. The tournament flank data show exactly how a protected scalar family can conceal an exponentially growing covariance defect, and how one particular relative scaling normalizes it. For GRH the relevant estimate is for the **undamped** arithmetic coefficients; inserting an artificial damping factor can hide an off-line mode. For deterministic Collatz, stationarity of a parity ensemble does not control the orbit of an individual positive integer. The shared lesson is to preserve the common branch comparisons and bound their joint error, not to equate the three conclusions.

## Exact replay

```js
"use strict";
const assert=require("node:assert/strict");
const mod=(x,m)=>(x%m+m)%m;
const norm=a=>a.reduce((t,x)=>t+x*x,0);
for(let q=1;q<=4096;q++)for(const e of [-1,1]){
 const m=4*q+e, target=q%2?(3*q+e)/2:q/2;
 assert.equal(mod((q%2?-1:1)*q*((m+1)/2),m),target);
}
for(let m=5;m<=99;m+=2)if(m%3)for(const e of [-1,1]){
 const h=(m+1)/2,f=Array.from({length:m},(_,i)=>(13*i*i+23*i+7)%113);
 const sum=f.reduce((a,b)=>a+b,0);for(let i=0;i<m;i++)f[i]=m*f[i]-sum;
 const pick=(f,i,b)=>f[mod(h*(b?3*i+e:i),m)];
 const S=f.map((_,i)=>pick(f,i,0)+pick(f,i,1)),D=f.map((_,i)=>pick(f,i,0)-pick(f,i,1));
 const SS=f.map((_,i)=>pick(S,i,0)+pick(S,i,1)),SD=f.map((_,i)=>pick(S,i,0)-pick(S,i,1));
 assert.equal(4*norm(f)-norm(S),norm(D));const loss=16*norm(f)-norm(SS);
 assert.equal(loss,4*norm(D)+norm(SD));assert.ok(5*m*m*loss>=64*norm(f));
}
const debt=x=>{let d=0;while(x){const q=Math.floor(x/2);d+=x%2?q+1:-(q%2);x=q}return d};
for(let d=1;d<=40;d++)assert.equal(debt(2+2**(d+1)),2**(d-1)+(d===1));
let first;
for(let x=2;x<=1790&&!first;x+=2)for(let t=1;547*t<=3*x;t++){
 const y=2*x+164*t;if(debt(x)+debt(y)===711*t){first=[x,y];break}
}
assert.deepEqual(first,[1790,3908]);
// Count Hamiltonian paths directly by splitting the board at the apex.
const body=[470,508,504,497,480,449,384,256,0];
const incoming=407,lo=[...body.map((r,i)=>r+((incoming>>i&1)<<9)),511^incoming],hi=lo.slice();
for(const [i,j] of [[1,9],[1,3],[3,4],[3,7],[4,7],[5,8],[6,9],[8,9]]){
 hi[i]^=1<<j;hi[j]^=1<<i;
}
function subset(A,rev){
 const n=9,D=Array.from({length:512},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)D[1<<i][i]=1;
 for(let s=1;s<512;s++)for(let i=0;i<n;i++)if(D[s][i])for(let j=0;j<n;j++)if(!(s>>j&1)){
  if(rev?(A[j]>>i&1):(A[i]>>j&1))D[s|1<<j][j]+=D[s][i];
 }
 return D;
}
function types(bits){
 const map=new Map();
 for(let s=0;s<2**bits.length;s++){
  let end=2,start=2; // 2 = empty, 1 = usable, 0 = not usable.
  for(let i=0;i<bits.length;i++)if(s>>i&1)end=1-bits[i];else if(start===2)start=bits[i];
  const id=3*end+start;map.set(id,1+(map.get(id)||0));
 }
 return [...map].map(([x,n])=>[Math.floor(x/3),x%3,n]);
}
function count(A,x,y){
 const D=subset(A,false),E=subset(A,true),S=511;
 const LT=types(Array.from(x.toString(2),Number));
 const RT=types(Array.from(y.toString(2),Number).reverse().map(x=>1-x));
 let total=0n;
 for(let p=0;p<=S;p++){
  const q=p^S,pre=p?D[p].reduce((a,b)=>a+b,0):1,post=q?D[q].reduce((a,b)=>a+b,0):1;
  const seen=D[p].reduce((a,b,i)=>a+b*(A[i]>>9&1),0),unseen=E[q].reduce((a,b,i)=>a+b*(A[9]>>i&1),0);
  for(const [le,ls,ln] of LT)for(const [re,rs,rn] of RT){
   const l=re!==2?re*pre:p?seen:le===2?1:le;
   const r=ls!==2?ls*post:q?unseen:rs===2?1:rs;
   total+=BigInt(l)*BigInt(r)*BigInt(ln)*BigInt(rn);
  }
 }
 return total;
}
for(const x of [2,4,8,64,1024]) {
 const n=BigInt(64*x+23),h=n*(n-1n)+1n;
 assert.equal(count(lo,x,2*x),h);assert.equal(count(hi,x,2*x),7n*h);
}
const [x,y]=first;
assert.equal(count(lo,x,y),14331737897n);assert.equal(count(hi,x,y),100322165279n);
console.log("Checked centered edges and two-step losses; independently counted the paired and first off-rail boards.");
```
