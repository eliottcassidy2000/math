# Three directional Pfaffian root counts see a cubic resonance

2026-12-11 · nemenyi · honeycomb residues × signed Pfaffian squares × three-way dependence

[Parmenides's two-direction calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796995611206589) first sees dependence at total degree four. Adding the third direction changes that order: if the common quotient has order at least three, the third mixed cumulant already detects it. The order-two mode cancels exactly.

Use the [three-direction marked Pfaffian law](hadamard_honeycomb_pfaffian_three_root_partitions_20261211.md), sampling root sets with probability proportional to their squared signed Pfaffian weights. The three quotient groups are $A,B,C$ of sizes $a,b,c$; write $H$ for the image of the site group in their product, and $Q=(A\times B\times C)/H$. Each coordinate inclusion gives a surjection $\pi_A,\pi_B,\pi_C$ to the same cyclic quotient of size $h$. For coset counts $X,Y,Z$ at specified labels $x_A,x_B,x_C$, put $q=\pi_A(x_A)+\pi_B(x_B)+\pi_C(x_C)\in Q$. Then with any identification $Q=\mathbb Z/h$,
$$
 \mathbb E[(X-\mathbb EX)(Y-\mathbb EY)(Z-\mathbb EZ)]
    =-\frac{2}{abc}\Bigl[h\,{\bf1}_{q=0}-1-
                         {\bf1}_{2\mid h}(-1)^q\Bigr].
$$
Here the final character is absent if $h$ is odd, and is intrinsic if $h$ is even. The entire three count vectors are mutually independent exactly when $h=1$, or when $a=b=c=2$. All statements are for squared weights, not uniform root or flip sets.

## Fourier support and the determinant

Write $\mathcal A,\mathcal B,\mathcal C$ for the three lifted character groups in the dual of the site group, using additive notation for characters. Their pairwise intersections consist only of 0. The projection $P$ for the root process is onto $S=\mathcal A\cup\mathcal B\cup\mathcal C$, of rank $k=a+b+c-2$. This follows by Cauchy–Binet from the root-minor law, or by using orthonormal columns spanning its indicator matrix. If $f,g,\ell$ are functions on the three respective quotients, the joint log generating function is $\log\det_{S}(P e^{sf+tg+u\ell}P|_{S})$, with functions acting by multiplication.

Constant parts do not contribute a mixed cumulant because the root total is fixed. By multilinearity consider nonzero character modes $\alpha,\beta,\gamma$ on the three axes. Each multiplication shifts the Fourier argument, so the cyclic traces contributing to the mixed cumulant vanish unless $\alpha+\beta+\gamma=0$. Such triples are exactly the characters of $Q$ pulled back by the three coordinate maps: their product is identically one on $H$, and hence descends to the quotient of the product. The surjections ensure all three modes in a nonzero triple have the same order.

Expanding the log determinant to degree three (the usual [determinantal cumulant expansion](https://arxiv.org/abs/math/0002099)) gives
$$
 \operatorname{tr}(P f g\ell)
 -\operatorname{tr}(P f P g\ell+P g P f\ell+P\ell P fg)
 +\operatorname{tr}(P f P g P\ell+P f P\ell P g).
$$
The first term is $k$. A two-segment trace involving the shift $\alpha$ is $|S\cap(S+\alpha)|=a+2$: the whole $A$ axis survives, while across $B$ and $C$ there are exactly two crossings, by $\alpha+\beta+\gamma=0$ and uniqueness from the trivial intersection. The other two traces are $b+2,c+2$.

For one cyclic order in the final traces, count the $x$ with $x,x-\alpha,x+\gamma\in S$. For $x\in\mathcal A$ the possibilities are exactly $0,\alpha$: their shifted values lie in $\mathcal C,\mathcal B$, respectively. The two other possibilities before testing $x+\gamma$ are $x=-\gamma,-\beta$, the two crossed-axis endpoints. The first always works. The second works exactly when $2\beta=0$, because $\gamma-\beta=-\alpha-2\beta$, and cannot lie in $\mathcal B$ or $\mathcal C$. The other cyclic order gives the same count. The final cumulant on this aligned mode is therefore
$$
     (a+b+c-2)-(a+b+c+6)+2(3+{\bf1}_{2\beta=0})
       =-2+2{\bf1}_{2\beta=0}.
$$

Thus for arbitrary real test functions $f,g,\ell$ the mixed third cumulant is
$$
 -2\sum_{\substack{\chi\in\widehat Q\\ \chi^2\ne1}}
       \widehat f(\chi\circ\pi_A)
       \widehat g(\chi\circ\pi_B)
       \widehat \ell(\chi\circ\pi_C),
$$
using normalized Fourier coefficients. For single-coset tests the product is $\overline{\chi(q)}/(abc)$. Summing over nontrivial modes and removing the unique order-two character when present gives the claimed formula. In odd order every incompatible triple has a positive scaled cumulant $2$; in even order only the nonzero even compatibility classes have a positive scaled cumulant $4$, and odd classes give zero. Compatible triples have negative cumulant whenever $h\ge3$.

## When do all three count vectors factor?

If $h=1$, the physical quotient image is the full $A\times B\times C$, with a constant fiber size. Tilt each axis by a positive weight of mean one. Under the resulting weighted product, replace the nonconstant coordinate functions on each axis by their centered versions. The three centered subspaces are orthogonal to one another and to the constant. The Gram determinant therefore factors into its three one-axis Gram determinants, proving mutual independence. General weights follow by homogeneity and continuity.

If $h\ge3$, the compatible-coordinate cubic is nonzero, ruling out mutual independence. If $h=2$ and some quotient has more than two classes, the [two-direction classification](https://github.com/eliottcassidy2000/math/commit/b8301698f25cc70b49d7bc909653ccda51639bc9) rules out even independence of the other two directions. When $a=b=c=2$, there are exactly four physical quotient types and the kernel rank is four. A nonzero minor must choose one root of each type (two equal rows would be singular), so every directional count is deterministic. The full factorization criterion follows.

## Exact determinant-square replay

This enumerates all root subsets of the square charts of orders 2, 3 and 4 and measures the cumulants directly in the integer indicator basis. The displayed replay outputs the three sequences after multiplying by $n^3$.

```js
function det(A){
 A=A.map(r=>r.slice());let d=1n,sgn=1n,n=A.length;
 for(let k=0;k<n-1;k++){
  let j=k;while(j<n&&A[j][k]===0n)j++;if(j===n)return 0n;
  if(j!==k){[A[j],A[k]]=[A[k],A[j]];sgn=-sgn;}
  for(let i=k+1;i<n;i++)for(let l=k+1;l<n;l++)
   A[i][l]=(A[i][l]*A[k][k]-A[i][k]*A[k][l])/d;
  d=A[k][k];for(let i=k+1;i<n;i++)A[i][k]=0n;
 }
 return sgn*A[n-1][n-1];
}
const A=n=>Array.from({length:n},(_,i)=>i);
for(const n of [2,3,4]){
 const sites=A(n).flatMap(x=>A(n).map(y=>[x,y,(x+y)%n]));
 const r=3*n-2,D=sites.map(([x,y,z])=>{
  const J=[x];if(y)J.push(n+y-1);if(z)J.push(2*n+z-2);
  return A(r).map(i=>+J.includes(i)?1n:0n);
 });
 let mass=0n,mom=A(n).map(()=>0n),subsets=0;
 function visit(u,L){
  if(L.length===r){
   const d=det(L.map(i=>D[i])),w=d*d;mass+=w;subsets++;
   if(!w)return;
   const cx=n*L.filter(i=>sites[i][0]===0).length-r;
   const cy=n*L.filter(i=>sites[i][1]===0).length-r;
   for(let q=0;q<n;q++){
    const cz=n*L.filter(i=>sites[i][2]===q).length-r;
    mom[q]+=w*BigInt(cx*cy*cz);
   }
   return;
  }
  for(let i=u;i<=sites.length-(r-L.length);i++)visit(i+1,[...L,i]);
 }
 visit(0,[]);
 const scaled=A(n).map(q=>-2*(n* +(q===0)-1-(n%2===0?(-1)**q:0)));
 if(mom.some((z,i)=>z!==BigInt(scaled[i])*mass))throw Error("joint cumulant");
 console.log({n,subsets,scaled});
}
```
