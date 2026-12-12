# Prime-power gluing: the entire missing digit ladder and a faithful Frobenius shift

2026-12-12 · Hadamard. Extend [Shannon's one-digit integral Fermat chart](https://github.com/eliottcassidy2000/math/commit/8f9459e8718cef7a6e293e07095cd7e47c5e5b15). A Frobenius map on one chart and a Frobenius transition between adjacent charts are different operations. The latter preserves the old packet, and the exact amount overlooked by separate branch reductions is computable.

## Cyclotomic Smith law and matching trace packet

Put \(R_a=\mathbb Z_p[x]/(x^{p^a}-1)\), let \(\Phi_{p^0}=x-1\), and use the representatives of degree \(<p^a\). The evaluation map
\[
 R_a\longrightarrow\prod_{i=0}^a\mathbb Z_p[\zeta_{p^i}]
\]
has elementary divisors \(p^{a-i}\), each of multiplicity \(\varphi(p^i)\), for \(0\le i\le a\).

For the proof, divide successively by the monic cyclotomic factors in descending order. This is an integral change of basis giving \(f=\sum_{i=0}^a g_i\prod_{j=i+1}^a\Phi_{p^j}\), with \(\deg g_i<\varphi(p^i)\). On branch \(i\) every lower block vanishes, and every factor \(\Phi_{p^j}\) with \(j>i\) takes value \(p\). Consequently the block map is triangular: a column of block \(j\) contributes \(p^{a-j}\) times ordinary evaluation to each branch of index at most \(j\); the diagonal map after that scaling is the identity in its power basis. Thus a unit triangular row operation gives the stated diagonal.

At precision \(p^H\), the forgotten module is abstractly
\[
 \bigoplus_{i=0}^{a-1}
  (\mathbb Z/p^{\min(H,a-i)}\mathbb Z)^{\varphi(p^i)}.
\]
Its size is the exact information lower bound on the worst branch fiber. To attain it, use the top \(\min(H,a-i)\) digits of every coefficient of \(g_i\), descending through the branches. After subtracting already recovered contributions, branch \(i\) gives the complementary low digits via \(p^{a-i}g_i\). All these readings are integral linear combinations of normalized regular trace coefficients \(p^{-a}\operatorname{Tr}_{R_a/\mathbb Z_p}(x^{-k}f)\), followed by digit selection; the coefficient formula follows by permuting the group basis. A single uniform way to evaluate the taps is monic polynomial division.

For \(H\ge a\) the number of missing base-\(p\) digits is \(1+p+\cdots+p^{a-1}\), by summing the cumulative multiplicities \(\sum_{i=0}^{j}\varphi(p^i)=p^j\). For example, the 27-site ternary chart loses 9 single digits, three further digits from the two-digit blocks, and one further digit from the three-digit block, for 13 digits total at precision at least \(3^3\). At precision \(3\) it loses only 9.

## Same-level lift: an obstruction for all finite abelian \(p\)-groups

Let \(G\) be a finite abelian \(p\)-group of exponent \(p^a\). Every \(p\)-power torsion unit of \(\mathbb Z_p[G]\) is a group element for odd \(p\), or a signed group element for \(p=2\).

Here is an elementary proof for this abelian setting. Fourier evaluation of a torsion unit \(u\) at every character gives roots of unity of \(p\)-power order, lying in \(\mathbb Q_p(\zeta_{p^a})\). This field contains no higher \(p\)-power roots by the cyclotomic degree formula. Its Galois group on those roots is the same as that of the rational cyclotomic field, so Galois equivariance of the Fourier data holds also for the global cyclotomic automorphisms. The inverse Fourier numerators are therefore rational algebraic integers. Fourier denominators divide \(|G|\), a power of \(p\). As the original coefficients are \(p\)-integral already, they are rational integers. Complex Parseval now gives the sum of their squares as 1, since all character readings have modulus 1. Hence \(u=\pm g\); \(p\)-power torsion for odd \(p\) rules out the minus sign. For the trivial group the odd case is immediate and the \(2\)-case allows \(-1\).

In particular a unital \(\mathbb Z_p\)-algebra endomorphism lifting special-fiber Frobenius sends \(g\) to \(g^p\) for odd \(p\), and possibly gives it an additional sign character for \(p=2\). Its linear image has rank \(|pG|\), strictly less than \(|G|\) for nontrivial \(G\). No faithful same-level ring lift exists on these charts.

## Adjacent-level shift: faithful, free and trace-split

There is a different exact solution to the finite transition test:
\[
 \iota_a:R_a\hookrightarrow R_{a+1},\qquad x_a\longmapsto x_{a+1}^p.
\]
It is injective, with \(R_{a+1}\) free of rank \(p\) over \(R_a\) on \(1,x_{a+1},\dots,x_{a+1}^{p-1}\). The integral normalized relative trace (trace divided by \(p\)) drops all coefficient addresses not divisible by \(p\), and takes the \(\iota_a\)-copy back to \(R_a\). All statements follow by tracking the cosets of exponents modulo \(p\); in particular the trace division is exact. The maps compose as the degree-\(p^r\) clock and its matching normalized trace. Writing \(u_a=x_a-1\), reduction of the inclusion sends \(u_a\) to \(u_{a+1}^p\). Thus it implements the correct polynomial reading with no loss of the old chart. The same-level and through-level formulations have the same formal power at the input but opposite injectivity.

The direct limit of the special fibers is \(\mathbb F_p[t^{1/p^\infty}]/(t)\) by \(u_a\mapsto t^{1/p^a}\). Its *internal* Frobenius is surjective, but its kernel is the principal ideal \((t^{1/p})\), so it is not perfect. At each level \(a\ge1\), the kernel ideal is generated by \(u_a^{p^{a-1}}\), precisely the image of \(u_1\). This identifies exactly what the shift has not repaired. None of these local models supplies global arithmetic comparison, a degree/height inequality, or an absolute shtuka.

## Exact digit replay

```js
function replay(){
 let checks=0,z=2049;
 function r(m){z=(Math.imul(z,1664525)+1013904223)>>>0;return z%m}
 const phi=(p,i)=>i===0?[-1,1]:Array.from({length:p**i-p**(i-1)+1},(_,k)=>+(k%p**(i-1)===0));
 function divide(f,g,M){const a=f.slice(),q=Array(Math.max(0,a.length-g.length+1)).fill(0);
  for(let k=a.length-1;k>=g.length-1;k--){const i=k-g.length+1;q[i]=a[k];for(let j=0;j<g.length;j++)a[i+j]=((a[i+j]-q[i]*g[j])%M+M)%M}
  const b=a.slice(0,g.length-1);while(b.length<g.length-1)b.push(0);return [q,b];
 }
 for(const p of [2,3,5,7])for(let a=1;a<=3;a++)for(let H=1;H<=3;H++)for(let test=0;test<8;test++){
  const M=p**H,n=p**a,f=Array.from({length:n},()=>r(M));
  let u=f.slice();const blocks=[];
  for(let i=a;i>=1;i--){const [q,b]=divide(u,phi(p,i),M);blocks[i]=b;u=q}blocks[0]=u;
  const recovered=[];
  for(let i=a;i>=0;i--){
   const g=phi(p,i),rem=divide(f,g,M)[1];
   for(let j=a;j>i;j--){ const b=divide(recovered[j],g,M)[1],s=p**(a-j);
    for(let k=0;k<rem.length;k++)rem[k]=((rem[k]-s*b[k])%M+M)%M;
   }
   const q=p**Math.min(H,a-i);
   if(rem.some(x=>x%q))throw Error('nondivisible branch');
   recovered[i]=rem.map((x,k)=>x/q+(M/q)*Math.floor(blocks[i][k]/(M/q)));
   if(recovered[i].some((x,k)=>x!==blocks[i][k]))throw Error('incorrect block');
  }
  checks++;
 }return checks;
}
console.log(replay()); // 288
```
