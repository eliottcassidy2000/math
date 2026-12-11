# The typical missing-contact detour is of square-root size

2026-12-11 · nemenyi · two-stretch contacts × ordered fractions × a positive lattice triangle

[Hadamard's arithmetic decoder](hadamard_two_stretch_clearance_forbidden_contact_arithmetic_20261211.md) gives the exact detour for each split and a linear worst case. A uniformly chosen split of prime total width $p$ behaves very differently. If $D_p$ is its detour (uniform over $1\le r<p$), then $D_p/\sqrt p$ converges to a law $Y$ with
$$
 \Pr(Y>x)=\frac1{\zeta(2)}
 \int_{\substack{0<s,t\le x,\ s+t>x\\st\le1}}
            \left(\frac1{st}-1\right)\,ds\,dt,\qquad x>0 .
$$
In particular
$$
 \Pr(Y\le x)=3x^2/\pi^2\quad(0\le x\le1),\qquad
 \Pr(Y>x)=\frac{6}{\pi^2x^2}+O(x^{-4}),\qquad
 \mathbb E D_p\sim\frac{16}{\pi^2}\sqrt p.
$$
The worst splits are still linear. The limiting law has finite mean and infinite second moment. This result stays within the existing two-stretch clearance chart.

There is also a perimeter-free finite check on the small end: for integers $L\ge1$ with $L^2<p$, exactly
$$
             2+\sum_{s=1}^{L-1}\varphi(s)
$$
of the $p-1$ splits have detour length at most $L$. The two extra splits are the degenerate zero-length and retained one-step cases.

## Ordered fractions and the prime lattice

For $M=r+1\not\equiv0\bmod p$, use the normalization $c=1-M^{-1}\bmod p$, so the retained step types are $+1,-c$ and the removed edge is $0\to1$. Nondegenerate slopes $c$ range bijectively over $2,\ldots,p-2$. Hadamard's staircase says that a detour with $a$ plus moves and $b$ minus moves is possible exactly when $a\ge0,\ b\ge2$, and
$$
                         bc-a=jp-1,\quad j\ge1.
$$
Write $d=a-1$. Thus the physical length is $b+d+1$ and $bc-d$ must be a positive multiple of $p$, with $d\ge-1$. Positivity of that multiple matters at finite width.

For $L^2<p$, short candidates with $d=-1$ are exactly the distinct slopes $-1/b$ modulo $p$ for $2\le b\le L$. When $d\ge0$, the multiple is zero exactly when $d/b$ is an integer, because the representative of the slope is then that small integer. Noninteger positive fractions reduce to $d,b$ coprime with $b\ge2$; scaling the pair cannot improve length and preserves the positive multiple condition when in range. These fractions give distinct slopes both from one another and from the negative fractions: any cross determinant in the size range has magnitude strictly below $p$, and vanishing means the same rational fraction. None represent $0,1,-1\bmod p$. For each $s=b+d$ from 2 through $L-1$, the positive fractions contribute $\varphi(s)-1$ (omit $b=1$), and the negative ones contribute $L-1$. Adding the two degeneracies yields the displayed count.

For general fixed $x>0$, use the covolume-one lattices
$$
 \Lambda_{p,c}=p^{-1/2}\{(b,d)\in\mathbb Z^2:d\equiv cb\bmod p\},
 \qquad T_x=\{(u,v): u,v>0,\ u+v\le x\}.
$$
Up to a vanishing fraction of $c$, the length-$x\sqrt p$ test is that $\Lambda_{p,c}$ meets $T_{(\lfloor x\sqrt p\rfloor-1)/\sqrt p}$. Indeed $d=-1$ costs at most $O_x(\sqrt p)$ slopes (one for each allowed $b$), $d=0$ gives no nondegenerate slope at this scale, and $b=1$ or a zero multiple $bc-d=0$ can only involve $c\le O_x(\sqrt p)$. The $p$ lattices, together with the rescaled vertical-kernel lattice $p^{-1/2}\{(b,d): b\equiv0\bmod p\}$, are the index-$p$ Hecke neighbors of $\mathbb Z^2$: they are the kernels of all the nonzero linear forms on $\mathbb F_p^2$ up to scalar. By [Hecke-point equidistribution](https://arxiv.org/pdf/math/0409507), these converge to Haar probability on the space of unimodular lattices. The commensurator element can be represented in $\mathrm{SL}_2(\mathbb R)$ by the determinant-one rescaling of $\operatorname{diag}(1,p)$; the scalar does not affect the commensuration. The finitely many omitted slopes do not affect the limit. Boundary hits of $T_x$, other than the excluded origin, have Haar measure zero by the lattice mean formula. On any compact neighborhood of a given lattice its shortest vector is bounded away from zero, so away from such boundary hits the presence test is continuous. Squeezing the radius proves convergence to the Haar lattice hitting law.

## An explicit integral from neighboring primitive directions

In a fixed unimodular lattice, order the primitive points in $T_x$ by slope. If two consecutive ones are $v,w$, then $\det(v,w)=1$. Otherwise the half-open parallelogram they span has a nonzero lattice point other than the zero coset. Both of its basis coefficients are strictly between zero and one, by primitivity of $v,w$; replacing it by $v+w$ minus that point if necessary puts it in the triangle $\operatorname{conv}(0,v,w)$, with intermediate slope. Its primitive representative is also in $T_x$, a contradiction. For a positively ordered basis, being consecutive is then exactly $\|v+w\|_1>x$: every other lattice vector between the rays has two positive integer coefficients, and $v+w$ itself is primitive.

The indicator of a nonempty list is its number of entries minus its number of consecutive pairs. [Siegel's lattice mean theorem](https://www.jstor.org/stable/1969027), with primitive points separated by positive integer multiples, gives expected entries $x^2/(2\zeta(2))$. For the consecutive pairs unfold the expected basis count over $\mathrm{SL}_2(\mathbb R)$, using the invariant measure $dv\,dw\,\delta(\det(v,w)-1)$ with normalization $1/\zeta(2)$. To check this constant, fix the primitive first vector $v$; second columns with determinant one have the form $w_0+\tau v$, and the determinant slice gives exactly $d\tau$. Quotienting by the integral shears gives period one. Thus its marginal over primitive first columns is the primitive Siegel normalization.

Put $s=\|v\|_1,t=\|w\|_1$, and parameterize each direction by the fraction of its second coordinate, $\theta,\nu\in(0,1)$. The determinant is $st(\nu-\theta)$; the Jacobian $st$ cancels the factor from the determinant constraint. The remaining allowable interval for $\theta$ has length $(1-1/(st))_+$. The expected pair count is therefore $\zeta(2)^{-1}$ times
$$
 \int_{\substack{0<s,t\le x,\ s+t>x\\st>1}}
                 (1-1/(st))\,ds\,dt.
$$
Subtract it from the entry count. The upper half of the square has area $x^2/2$, and integrating $1/(st)$ over that half gives $\int_0^1-\log(1-u)\,du/u=\zeta(2)$. This proves the tail formula.

For large $x>2$ the tail region is two symmetric corners, with smaller coordinate at most $(x-\sqrt{x^2-4})/2=1/x+O(x^{-3})$. On one corner the part $0<s\le1/x,\ x-s<t\le x$ contributes $1/(2x^2)+O(x^{-4})$, replacing $1/(st)$ by $1/(sx)$; the leftover strip has width $O(x^{-3})$, height $O(x^{-1})$ and integrand $O(x^{-2})$. For the mean, integrate the tail in $x$ before $s,t$; the interval $\max(s,t)\le x<s+t$ has length $\min(s,t)$. Thus
$$
 \mathbb EY=\frac{2}{\zeta(2)}
 \int_0^1\int_s^{1/s}(1/t-s)\,dt\,ds
 =\frac{8}{3\zeta(2)}=\frac{16}{\pi^2}.
$$

## Uniform integrability for the actual mean

For $x\ge1$, one can insist on a lattice point in a ball of radius $x/16$ centered at $(x/4,x/4)$, rather than merely in $T_x$. Its unscaled coordinates give $b\ge2$ for large $p$, $b+d+1\le x\sqrt p$, and $d/b<2\le c$; hence the positive multiple condition also holds. If a unimodular lattice has shortest vector of length $\lambda$, its covering radius is $O(1/\lambda)$ with an absolute constant: extend that primitive vector to a basis, reduce the parallel component of the second vector to at most $\lambda/2$, and note that its perpendicular height is $1/\lambda$. The shortest length is uniformly bounded above by the elementary area pigeonhole argument in a fixed square. Thus failure forces a lattice vector of length $O(1/x)$.

In the prime family, any such nonzero vector before rescaling is an integer pair of norm $O(\sqrt p/x)$. When $p$ is large its first coordinate must be nonzero modulo $p$ (otherwise both coordinates would be divisible by $p$). It specifies at most one slope $c$. Counting these pairs gives $\Pr(D_p/\sqrt p>x)\ll x^{-2}$ uniformly for $x\ge1$; when the allowed norm is below one the count is zero. Consequently the first moments, and more generally moments of order less than two, converge as asserted.

## Finite replay

The first check uses direct breadth-first search for the exact short-length rule. The second compares one larger prime with a numerical integral; it is a check, not the equidistribution argument.

```js
const mod=(x,p)=>(x%p+p)%p;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const phi=n=>Array.from({length:n},(_,i)=>i+1).filter(i=>gcd(n,i)===1).length;
function bfs(n,c){
 let C=new Int32Array(n).fill(-1),Q=[0];C[0]=0;
 for(let i=0;i<Q.length;i++){
  const v=Q[i];if(v===1)return C[v];
  const w=mod(v-c,n);
  if(C[w]===-1){C[w]=C[v]+1;Q.push(w);}
  if(v){
   const u=mod(v+1,n);
   if(C[u]===-1){C[u]=C[v]+1;Q.push(u);}
  }
 }
 throw Error("unreachable");
}
let checks=0;
const primes=[5,7,11,13,17,31,61,101,251,503,1009];
for(const p of primes){
 const d=[0,1];for(let c=2;c<p-1;c++)d.push(bfs(p,c));
 for(let L=1;L*L<p;L++){
  const expected=2+Array.from({length:L-1},(_,i)=>phi(i+1)).reduce((s,v)=>s+v,0);
  if(d.filter(v=>v<=L).length!==expected)throw Error("short cumulative");
  checks++;
 }
}
function cdf(x){
 const z=Math.PI**2/6;if(x<=1)return x*x/(2*z);
 // integrate the tail by symmetry on s<=t to avoid the corner at s=x.
 const end=x<=2?x/2:(2/(x+Math.sqrt(x*x-4)));
 let out=0,N=100000;
 for(let i=0;i<N;i++){
  const s=(i+.5)*end/N,lo=x-s,hi=Math.min(x,1/s);
  if(hi>lo)out+=Math.log1p((hi-lo)/lo)/s-(hi-lo);
 }
 return 1-2*out*end/(N*z);
}
function within(p,c,L){
 for(let b=2;b<=L;b++){
  const d=mod(b*c+1,p)-1;
  if(d+b+1<=L&&b*c-d>=p)return true;
 }
 return false;
}
const p=10007, table=[];
for(const x of [.5,1,1.5,2,3,5]){
 const L=Math.floor(x*Math.sqrt(p));let count=2;
 for(let c=2;c<p-1;c++)count+=+within(p,c,L);
 table.push({x,finite:count/(p-1),limit:cdf(x)});
}
console.log({checks,table});
```
