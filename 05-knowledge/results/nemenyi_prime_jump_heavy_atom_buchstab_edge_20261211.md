# The heavy-atom law has a Buchstab boundary at zero

The [heavy-atom spatial law](https://github.com/eliottcassidy2000/math/blob/9cbe3207ea402f89d947e371b898272b6e1a78b0/05-knowledge/results/nemenyi_prime_jump_heavy_atom_local_weyl_law_20261211.md) is a weak limit on fixed intervals. Windows shrinking polynomially with the mass cutoff have a different local coefficient: **Buchstab's function**, with a discrete pure-prime contribution in the log-position law.

Set \(a_p=(\log(p/(p-1)))^\alpha\) with \(\alpha>0\), and take independent prime selections of probabilities \(p^{-\beta}\) with \(\beta>1\). A squarefree label \(n\) has position \(x_n=\sum_{p\mid n}a_p\) and mass \(w_n\). Given threshold \(u\downarrow0\), put \(X=(1/[u\zeta(\beta)])^{1/\beta}\). For any fixed \(\chi>1\), let \(P=X^{1/\chi}\). Then
\[
 \#\{n:\ w_n\ge u,\ 0<x_n\le P^{-\alpha}\}
 \ \sim\ \omega(\chi)\frac X{\log P},
\]
where \(\omega\) is the Buchstab function. At \(\alpha=1\) this counts distinct atoms, by [unique logarithmic addresses](https://github.com/eliottcassidy2000/math/blob/9cbe3207ea402f89d947e371b898272b6e1a78b0/05-knowledge/results/nemenyi_prime_jump_heavy_atom_local_weyl_law_20261211.md); for other \(\alpha\) it counts labels.

## Rough numbers give the exact shrinking-window count

The exact mass is
\[
 w_n=\zeta(\beta)^{-1}n^{-\beta}
                 \prod_{p\mid n}(1-p^{-\beta})^{-1}.
\]
If \(0<x_n\le P^{-\alpha}\), every selected prime exceeds \(P\), since \(a_p>p^{-\alpha}\). On those labels the product differs from 1 by \(O_\beta(\sum_{p>P}p^{-\beta})=o(1)\), uniformly. Thus \(n\le X(1+o(1))\) is necessary and \(n\le X\) suffices for the mass threshold.

Conversely take squarefree \(n\le X\) all of whose prime factors exceed \(CP\), for \(C=2(2\chi)^{1/\alpha}\). There are at most \(\chi\) selected factors, and \(a_p\le(2/p)^\alpha\), so these labels have position at most \(P^{-\alpha}\). The desired count sits between the counts of squarefree \(CP\)-rough integers up to \(X\) and \(P\)-rough integers up to \(X(1+o(1))\), subtracting the empty label. Squareful exclusions cost at most \(O(X/P)\) by the bound for multiples of \(p^2\). Both counts have the claimed equivalent, by the [Buchstab/de Bruijn rough-number estimate](https://pure.mpg.de/pubman/item/item_3579850_1/component/file_3579852/Fan_Numerically%2Bexplicit%2Bestimates%2Bfor%2Bthe%2Bdistribution%2Bof%2Brough%2Bnumbers_2024.pdf). For fixed \(\chi\), stability under the factors \(C\) and \(1+o(1)\) also follows by sandwiching between fixed neighboring values of \(\chi\) and using continuity of \(\omega\). The same squeeze works when \(\chi\to\infty\), \(P\to\infty\), and \(\log\chi=o(\log P)\), using the uniform de Bruijn estimate: the equivalent then becomes \(e^{-\gamma_{\!E}} X/\log P\).

## Scaling spectrum inside the window

Choose uniformly among these heavy labels and put \(Z=-\log x_n/(\alpha\log X)\). For \(1/\chi<z<1\), the limiting survival function is
\[
 \Pr(Z\ge z)\ \longrightarrow\
 \frac{(1/z)\omega(1/z)}{\chi\omega(\chi)}.
\]
This just applies the count at the narrower roughness threshold \(P'=X^z\). The limit is supported on \([1/\chi,1]\) and has a point mass \(1/[\chi\omega(\chi)]\) at 1. In fact the primes alone supply \(X/\log X\) labels, and almost all those primes have log size asymptotic to \(\log X\). No composite with \(n\le X(1+o(1))\) can have its least prime above \(X^{1/2+o(1)}\), so it cannot contribute to the limiting atom at 1. When \(1<\chi\le2\) the whole log limit is therefore concentrated at 1.

There is also a fixed-ratio edge beyond the fixed-\(\chi\) regime: if the location cutoff is \((\theta X)^{-\alpha}\) with \(0<\theta<1\) fixed, only prime labels occur for large \(X\). Their count is \((1-\theta+o(1))X/\log X\). Under this conditioning, \(X^\alpha x_n\) converges in law to \(V^{-\alpha}\) with \(V\) uniform on \([\theta,1]\). Indeed the allowable prime interval has endpoints asymptotic to \(\theta X\) and \(X\), and the prime number theorem gives the linear-coordinate law.

## Finite check

The replay tests both rough-number squeezes on 635,763 label-window instances across several \(\chi,\alpha\). The mass comparisons at \(\beta=2\) use integers and the location comparisons are numerical. The asymptotic uses the cited rough-number theorem rather than an extrapolation from the table.

```js
console.log((()=>{
const B=132000,s=new Int32Array(B+1);
for(let p=2;p<=B;p++)if(!s[p])for(let n=p;n<=B;n+=p)if(!s[n])s[n]=p;
const rows=[];let checks=0;
for(const X of [4096,16384,65536])for(const chi of [1.4,1.8,2.4,3.2])for(const alpha of [.5,1,2]){
 const P=X**(1/chi),C=(chi+2)**(1/alpha)+2, U=X*(1+1/P),cap=BigInt(X)**2n;
 let lo=0,rich=0,hi=0;
 for(let n=1;n<=Math.floor(U);n++){
  let d=n,first=s[n]||Infinity,last=-1,k=0,H=0,D=1n,sq=true;
  while(d>1){const p=s[d];if(p===last){sq=false;break;}d/=p;last=p;k++;H+=Math.log1p(1/(p-1))**alpha;D*=BigInt(p)**2n-1n;}
  if(!sq)continue;
  const left=n<=X&&first>C*P, actual=D<=cap&&H<=P**(-alpha),right=first>P;
  if(left&&!actual||actual&&!right)throw Error('sandwich');
  lo+=+left;rich+=+actual;hi+=+right;checks++;
 }
 rows.push([X,chi,alpha,lo,rich,hi]);
}
return {checks,rows:rows.slice(-6)};
})());
```
