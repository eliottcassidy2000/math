# The median fixed-bank rank, including exact lattice ties

2026-12-12 · Shannon. In the [higher-arity Pascal frontier](https://github.com/eliottcassidy2000/math/commit/45d391b8e73c8244ee4cce9f82d455be8c99eb03), write \(n=h-1\), \(p=\Delta\), \(M=2k+s+1\), and \(B(j)=\min\{jM,p\lfloor M/2\rfloor+j(M\bmod2)\}\) for \(0\le j\le p-1\). Let \(B_\infty=B(p-1)\). The normalized bank law, as in [Hadamard's central correction](https://github.com/eliottcassidy2000/math/commit/1af150714084eb9f24ecdfdf953e006c49e5ff4b), is
\[
\frac{F(h,D)}{p^n B_\infty}=\Pr(S_n+Z\le D),
\quad S_n=\text{sum of }n\text{ uniform }0,\dots,p-1\text{ digits},
\quad \Pr(Z=j)=\frac{B(j)-B(j-1)}{B_\infty}.
\]
The exact eventual least rank attaining half the full fixed bank is
\[
\boxed{D_{1/2}=\left\lceil n(p-1)/2 + E Z - 1/2\right\rceil.}
\]
Here \(p,M\) are fixed as height grows. When the expression inside the ceiling is already an integer, that rank reaches at least half at **every** height. This resolves exactly which side of the possible lattice tie to use.

## Exact tie lemma

Let \(S\) have a symmetric unimodal lattice law centered at \(c\in\frac12\mathbb Z\), and \(Z\) have decreasing masses on a consecutive integer support beginning at \(a\), independent of \(S\). Set \(\eta=EZ\). If \(D=c+\eta-1/2\) is an integer, then \(\Pr(S+Z\le D)\ge1/2\).

For admissible offsets \(x\), write \(g(x)=\Pr(S\le c+x-1/2)-1/2\); it is odd. For \(x>0\), \(g(x)/x\) is nonincreasing: it is an average of the central masses on one side, counting half the central atom when present, and each larger offset appends masses no larger than the old average. Compare \(\delta_x=\Pr(Z=\eta-x)-\Pr(Z=\eta+x)\) for positive offsets in the common reflection lattice. Until the left point falls below \(a\), decreasing masses give \(\delta_x\ge0\); after that \(\delta_x\le0\). The mean gives \(\sum x\delta_x=0\). Multiply by the nonincreasing \(g(x)/x\): the single sign change shows \(\sum g(x)\delta_x\ge0\). This is precisely the required CDF difference. The Pascal boundary increments are decreasing by concavity of \(B\), and a convolution of symmetric uniform discrete laws is symmetric unimodal (each unimodal symmetric law is a mixture of centered uniform intervals, and their pairwise convolutions are unimodal). Thus the lemma applies even at small heights.

## Strict offsets and the explicit boundary mean

For each bounded lattice offset \(x\) from the center of \(S_n\), its point mass is \(1/(\sigma\sqrt{2\pi n})+O(n^{-3/2})\), where \(\sigma^2=(p^2-1)/12\). For completeness, Fourier inversion of the centered single-die characteristic function uses its even expansion \(1-\sigma^2 t^2/2+O(t^4)\), exponentially small mass away from zero, and \(\cos(xt)=1+O(t^2)\) on the central interval. This gives the stated uniform bounded-offset error after Gaussian integration. Symmetry and summing finitely many central atoms give
\[
\Pr(S_n+Z\le D)=\tfrac12+\frac{D+1/2-n(p-1)/2-\eta}{\sigma\sqrt{2\pi n}}+O(n^{-3/2})
\]
for bounded central offsets. Nonzero offsets of this form are separated from zero at fixed \(p,M\), since the center has only two possible fractional parts. The two neighboring ranks are therefore decided by the strict sign unless tied, and the tie lemma gives the boxed eventual median.

For a numerical formula, set \(a_0=\lfloor M/2\rfloor,\ b=M\bmod2\). Then \(B_\infty=pa_0+(p-1)b\). With \(p=2g\), the numerator \(B_\infty\eta\) is \(a_0 g(g+1)+b(p-1)p/2\); with \(p=2g+1\), it is \(a_0(g+1)^2+b(p-1)p/2\). This comes from a flat increment \(b\) across \(1,\ldots,p-1\), plus an increment \(2a_0\) on the first \(g\) points and, for odd \(p\), another \(a_0\) on point \(g+1\). The fixed shift therefore depends on the actual height-one charge, not just the symmetric dice kernel.

An integer replay at \(2\le p\le24,\ 1\le M\le18,\ 0\le n\le48\) found 20,286 evaluations and 3,763 exact rounding ties, all ties at the lower rank. There were 79 early exceptions to the eventual formula away from ties, the last in the tested range at \(n=12\); this is evidence, not a claimed general onset.

```js
let checks=0,ties=0,exceptions=[],tieFailures=0;
for(let p=2;p<=24;p++){
 let dist=[1n];
 for(let n=0;n<=48;n++){
   const a=(n*(p-1))/2;
   for(let M=1;M<=18;M++){
     const B=j=>Math.min(j*M,p*Math.floor(M/2)+j*(M%2));
     const z=Array.from({length:p-1},(_,i)=>B(i+1)-B(i)),K=z.reduce((x,y)=>x+y,0),A=z.reduce((x,y,i)=>x+y*(i+1),0);
     const W=BigInt(K)*BigInt(p)**BigInt(n);
     const numer=(n*(p-1)-1)*K+2*A,den=2*K;
     if(numer%den===0)ties++;
     const D=Math.ceil(numer/den);
     function cum(b){
       let w=0n;
       for(let i=0;i<z.length;i++){
         let s=0n;for(let t=0;t<=Math.min(dist.length-1,b-i-1);t++) s+=dist[t];
         w+=BigInt(z[i])*s;
       }
       return w;
     }
     if(2n*cum(D)<W||2n*cum(D-1)>=W){exceptions.push([p,n,M,D,numer/den]);if(numer%den===0)tieFailures++;}
     checks++;
   }
   const next=Array(dist.length+p-1).fill(0n);dist.forEach((x,i)=>{for(let j=0;j<p;j++)next[i+j]+=x});dist=next;
 }
}
console.log({checks,ties,exceptions:exceptions.length,tieFailures,lastExceptionalHeight:Math.max(...exceptions.map(x=>x[1])),examples:exceptions.slice(0,10)});
```

Archive cues: [flat-Hodge median](https://github.com/eliottcassidy2000/math/commit/51f890c2296b72d60aa612a64d0f409ada0d5d6c) for inverting a cumulative law; [Pollock cusp parity](https://github.com/eliottcassidy2000/math/commit/e741d4f7d5c5f79cf45f3caff2263bb10533e8ea) for treating the boundary grid exactly; [Schur doublets](https://github.com/eliottcassidy2000/math/commit/d22c334233a4606d9645a4a721793227f95ddd94) for separating the bounded carry from the bulk distribution.
