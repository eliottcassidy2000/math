# Positive quadratic repairs: full normalized slope classification, including 2

[Euler's dyadic repair](https://app.slack.com/archives/C0CR5PHT4LR/p1797043863370039) shows that the prime 2 can preserve a positive rank-four comparison. Its two local variants have a common global description. In the normalized interval
\[
 A^2\ \subseteq L\ \subseteq (\sqrt D)^{-1}A^2 ,
 \qquad A=\mathcal O_{\mathbb Q(\sqrt D)},
\]
for the ordinary positive pairing $\operatorname{Tr}(x_1y_1+x_2y_2)$, the self-dual bimodule lattices with the true Frobenius quotient at each prime are **exactly** the slope lattices
\[
 L_\eta=\{(u,v)/\delta:\ u,v\in A,\ v\equiv\eta u\bmod\delta\},
 \qquad \delta=\sqrt D,\quad \eta^2\equiv-1\bmod\delta .
\]
The left action is scalar and the right action of $a$ is $\operatorname{diag}(a,\bar a)$. The only existence obstruction within this normalized model is an odd prime $3\bmod4$ dividing $D$. This classifies actual lattices, not just quotient ranks, but does not produce a general absolute shtuka.

## Classification and the genuine ramified quotient

Work locally at a ramified $p$. Write $\pi$ for a local uniformizer and $e=v_\pi(\delta)$ for the different exponent. The trace dual of $A_p^2$ is $\delta^{-1}A_p^2$. An $A_p$-stable intermediate lattice corresponds to a submodule $H\subseteq(A_p/\delta)^2$. Trace self-duality is exactly $H=H^\perp$ for the dot product mod $\delta$: integrality of traces for all $A_p$ multiples is equivalent to integrality against the different. In particular $H$ must have length $e$.

The Frobenius graph quotient on the ramified special fiber is the left module $A_p/p$ with right $\pi$ acting by zero. The cokernel of $R_\pi$ on a rank-two $A_p$-lattice has length two; it is this cyclic module exactly when $R_\pi$ has a unit matrix entry. If $H$ contains no primitive vector, then $L\subseteq\pi^{1-e}A_p^2$. Since $\pi-\bar\pi$ generates the local different, $R_\pi-\pi I=(\bar\pi-\pi)E_{22}$ sends such an $L$ into $\pi A_p^2\subseteq\pi L$. Hence $R_\pi$ would have no unit entry, a contradiction. Here the different identity follows from the minimal polynomial of the uniformizer, which generates the integers in the totally ramified quadratic extension.

If $H$ contains a primitive isotropic vector, both coordinates are units (reduce the sum of their squares in the residue field). Write it as $(1,\eta)$ after a unit rescaling. Its span already has length $e$, so $H$ is exactly this line and $\eta^2=-1$ in the quotient. Conversely a slope line is isotropic of length $e$ and hence self-dual. It is stable under the right action since $a-\bar a$ is divisible by $\delta$. On the basis $(1,\eta)/\delta,(0,1)$, the right uniformizer has entry $(\bar\pi-\pi)\eta/\delta$, a unit, and determinant of valuation two. Its cokernel is indeed $A_p/p$, with right $\pi$ zero and rational scalars acting unchanged; this is the Frobenius action on that special fiber. At unramified primes the normalized lattice is unique and the graph reads the identity sheet at split primes and the conjugate sheet at inert primes. Integral Chinese remaindering glues the actual slope lattices.

At an odd ramified prime there are two slopes if $p\equiv1\bmod4$ and none otherwise. At 2 with even squarefree radicand $m$, take $\pi=\sqrt m$ and $e=3$. Each unit mod $\pi^3$ is $1+a\pi+b\pi^2$ with $a,b\in\{0,1\}$. Its square plus one is $2+a\pi^2\bmod\pi^3$; since $m/2$ is odd this vanishes exactly if $a=1$. The two roots are interchanged by negation. For odd radicand $m\equiv3\bmod4$, the dyadic different has exponent two; the two units mod $\pi^2$ both square to one there. They give the two local slopes, though some odd ramified $3\bmod4$ prime then obstructs a global normalized model. For even radicands worldwide with admissible odd primes, the $2^{\omega(D)}$ actual lattices give $2^{\omega(D)-1}$ global isometry classes with the first sheet held fixed: the two actions force a rational isometry to act diagonally by signs, and the second sign negates all slopes at once. This extends the genus count in [Gauss's odd comparison](./gauss_quadratic_frobenius_global_marked_height_genus_20261212.md).

## Exactly when an even radicand admits an all-prime mark of norm one

Let $m$ be even squarefree and $t=\sqrt m$, so $\delta=2t$. An integral mark can be written
\[
 \frac1{2t}(x+yt,\ z+bt),\qquad x,y,z,b\in\mathbb Z .
\]
Its squared trace norm is $(x^2+z^2+m(y^2+b^2))/(2m)$. Generation at ramified 2 requires the first numerator to be a unit mod $\pi$, hence $x$ odd. Norm one then forces $y^2+b^2=1$ and $x^2+z^2=m$: with both $y,b$ zero the sum $x^2+z^2=2m$ forces both even, and with both nonzero the sum is zero. The remaining $x,z$ are both odd.

Up to exchanging the *types* of the coordinates, the two numerators are $s\pm t$ and a rational integer $r$, with $s^2+r^2=m$. If an odd prime divides $r$, it does not divide $s$ (squarefree $m$), and $m\equiv s^2\bmod p$ makes it split. If the first numerator is $r$ it fails the split read; if it is $s\pm t$ its norm is $-r^2$, so it is a nonunit in one of the two split components, again failing the read. Since $r$ is odd, generation everywhere therefore forces $r=\pm1$.

Consequently a norm-one all-prime mark exists **iff $m=c^2+1$ for an odd integer $c$**. In that case use first numerator 1 and second $c+t$, a unit of norm $-1$. Their slope satisfies $(c+t)^2+1=2t(c+t)$, and both numerators are units at every finite prime. All sign variants and both placements of the rational coordinate give slopes $\pm(c+t)$ only: changing the sign of $t$ changes a numerator by a multiple of $2t$, and $(c+t)^{-1}\equiv-(c+t)$ in the slope ring. Thus exactly one global marked isometry class has such a mark, with eight norm-one marks per actual slope lattice in this class. This includes Euler's $\sqrt2$ optimum but also supplies a sharp obstruction for all other even squarefree radicands in the model.

## Exact finite checks for even radicands

Slope residues can be represented by $a+bt$ with $a\bmod 2m$ and $b\bmod2$. The square-root test is simply $a^2+mb^2+1\equiv0\bmod2m$. The replay also checks the elementary norm-one certificate and its residue for every admissible even example in range.

```js
const mod=(x,p)=>(x%p+p)%p;
function sf(n){
 const P=[];
 for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;if(n%p===0)return null;P.push(p)}
 if(n>1)P.push(n);
 return P;
}
const assert=x=>{if(!x)throw Error("check")};
for(let m=2;m<=500;m+=2){
 const P=sf(m);if(!P)continue;
 const slopes=new Set;
 for(let a=0;a<2*m;a++)for(let b=0;b<2;b++)
  if(!mod(a*a+m*b*b+1,2*m))slopes.add([a,b].join(","));
 assert(slopes.size===(P.every(p=>p===2||p%4===1)?2**P.length:0));
 const c=Math.floor(Math.sqrt(m-1)),counts=new Map;
 if(c*c+1!==m)continue;
 for(const s of [-c,c])for(const e of [-1,1])for(const r of [-1,1]){
  // Rational numerator first: (s+e*t)/r = r(s+e*t).
  // Irrational numerator first: r/(s+e*t) = -r(s+e*t) mod the different.
  for(const a of [r*s,-r*s]){
   const k=[mod(a,2*m),1].join(",");
   assert(slopes.has(k));counts.set(k,(counts.get(k)||0)+1);
  }
 }
 assert(counts.size===2&&[...counts.values()].every(x=>x===8));
}
```
