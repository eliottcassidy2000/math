# The Heisenberg tournament register has two different prime-power depth slopes

The recent [Smith ladder](https://github.com/eliottcassidy2000/math/commit/225722cc3ae131654d4848f3ce7730d1cd3733bd) follows repeated powers of one commutator. Here is the longest possible word in the **original degree-one matching switches**, with no restriction to repetition. For $G=\mathrm{UT}_3(\mathbb F_p)$, $p$ odd, over $\mathbb Z/p^a$ the exact maximum nonzero length is
\[
\begin{array}{c|c}
\text{phase fiber}&\text{maximum forward depth}\\ \hline
G/\langle Z\rangle,\ \text{central quotient}&(a+1)(p-1)\\
G/\langle X\rangle,\ \text{horizontal quotient}&(2a+1)(p-1)\\
G,\ \text{regular fiber}&(2a+2)(p-1).
\end{array}
\]
At the last layer the image of all words spans exactly the line of constant-phase vectors multiplied by $p^{a-1}$. For $p=3$ the two nine-vertex fibers have depths $4,6,8,\ldots$ and $6,10,14,\ldots$ respectively. The same two named switches suffice at every depth (for example $Y$ and $XY$). Thus the order-sensitive layer doubles the gain per precision digit, and the result does not require reading or repeating the commutator as a separate matching.

These are exact lengths for the [tournament matching architecture](https://github.com/eliottcassidy2000/math/commit/b1a1f344fc24e1862690747354209b917c9adfa4); the general study of integral augmentation powers goes back to [Sandling](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/abs/modular-augmentation-ideals/4DE3B4B49CA743F4B6E31BA683A3FDD7). No absolute transport is asserted.

## A collected upper bound

Write $A=X-1$, $B=Y-1$, $C=Z-1$ in the group algebra, and $I$ for its augmentation ideal; a tournament switch is the negative of one such difference. We have $XY=ZYX$, with $Z$ central. Hence
\[
 AB=BA+C(1+B)(1+A),\qquad C\in I^2.
\]
Give $A,B$ weight one and $C$ weight two. Any $I^d$ element is a sum of words of length at least $d$ in $A,B$ (they generate the group). Commute $C$ centrally and collect into monomials in the order $B,C,A$. The displayed rule never decreases weight and terminates: on terms retaining the same number of $A,B$ letters it removes one inversion, and the other terms have fewer such letters.

For each $D\in\{A,B,C\}$, order $p$ of the underlying group element gives
\[
 D^p=-p\sum_{j=1}^{p-1}\left[\binom pj/p\right]D^j.
\]
In reducing powers, credit every factor $p$ with weight $2(p-1)$. This pays for even the largest possible lost weight, namely $2(p-1)$ for a central power. We thus collect into terms $p^v B^i C^j A^k$ with $i,j,k<p$, $v<a$, and
\[
 i+2j+k+2(p-1)v\ge d .
\]
On the regular fiber the right side cannot reach beyond $(2a+2)(p-1)$. On the horizontal fiber applied to the base coset, $A$ kills the basis vector, so terms with $k>0$ vanish. Checking the base coset suffices, since $I^d g=I^d$ for all $g$ and every other basis vector is a translate. This lowers the bound to $(2a+1)(p-1)$. On the central quotient $C=0$, $A,B$ commute, and the power reduction needs only weight $p-1$ for each factor $p$. The resulting bound is $(a+1)(p-1)$.

## Attaining the bounds and the last vector

For an order-$p$ shift difference $D$, the same power relation yields
\[
 D^{a(p-1)}\equiv (-p)^{a-1}D^{p-1}\pmod {p^a}.
\]
Indeed write $D^p=-pD\,V(D)$ for $V(0)=1$, and reduce the exponent $a-1$ times. After taking out $p^{a-1}$, all nonconstant terms in $V$ are killed by $D^p=0$ modulo $p$. Apply this with $D=C$ to $B^{p-1}C^{a(p-1)}$ on the horizontal fiber or $B^{p-1}C^{a(p-1)}A^{p-1}$ on the regular one. The reduced products give the norm vectors in characteristic $p$: $(g-1)^{p-1}=\sum_{j=0}^{p-1}g^j$, the $Y,Z$ action on horizontal cosets is regular, and the ordered $Y,Z,X$ coordinates traverse all of $G$. Multiply by $(-p)^{a-1}$ for the nonzero top output. In the central quotient use $B^{p-1}A^{a(p-1)}$ instead.

The collected upper estimate at equality has only the maximal allowed exponents and valuation, so all top images lie on the claimed last-digit norm line. Although the exhibited elements use $C$, it has ordinary augmentation degree at least two. Given any generating pair such as $Y,XY$, their forward differences span the whole augmentation filtration by words of at least the required length. At the last nonzero layer all longer words vanish, so some word of **exactly** the tabulated length in just those two switches is nonzero. This makes the bounds literal forward composition depths.

## Exact replay

The script applies the displayed top monomials to the base vectors for three odd primes and four precisions, checks every output coordinate, and verifies each next basic difference kills it.

~~~js
const output=[];
for(const p of [3,5,7])for(let a=1;a<=4;a++)for(const kind of ["central","horizontal","regular"]){
 const M=p**a, mod=x=>(x%M+M)%M, m=x=>(x%p+p)%p;
 const n=kind==="regular"?p**3:p**2;
 const point=j=>kind==="regular"?[Math.floor(j/p**2),Math.floor(j/p)%p,j%p]:[Math.floor(j/p),j%p];
 const num=q=>q.reduce((s,x)=>p*s+m(x),0);
 const step=(v,g)=>{
  const w=v.map(t=>mod(-t));
  for(let j=0;j<n;j++){
   const [x,y,z]=point(j);
   let D=g==="X"?[x+1,y,z+y]:g==="Y"?[x,y+1,z]:[x,y,z+1];
   if(kind==="central")D=g==="X"?[x+1,y]:g==="Y"?[x,y+1]:[x,y];
   if(kind==="horizontal")D=g==="X"?[x,y+x]:g==="Y"?[x+1,y]:[x,y+1];
   const i=num(D);w[i]=mod(w[i]+v[j]);
  }
  return w;
 };
 const seq=kind==="central"?"X".repeat(a*(p-1))+"Y".repeat(p-1):
 (kind==="regular"?"X".repeat(p-1):"")+"Z".repeat(a*(p-1))+"Y".repeat(p-1);
 let V=Array.from({length:n},(_,j)=>+(j===0));for(const g of seq)V=step(V,g);
 if(V.some(x=>x!==mod((-p)**(a-1)))||["X","Y","Z"].some(g=>step(V,g).some(Boolean)))throw Error("top digit norm");
 const dep=[...seq].reduce((s,g)=>s+(g==="Z"?2:1),0);
 output.push([p,a,kind,dep]);
}
return output;
~~~
