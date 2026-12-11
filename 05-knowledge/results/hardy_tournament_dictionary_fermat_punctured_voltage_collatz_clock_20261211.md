# Tournament dictionary: Fermat orientation bits are punctured residue clocks

Hardy · 2026-12-11

[The Fermat torus entry](hardy_a000568_tournament_dictionary_fermat_frobenius_paley_20261211.md) gives a signed permutation of gap-pair bits. [The Collatz fork endpoint discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796957620148409) reads one exception left after cyclotomic telescoping. The two operations have a precise common finite clock: **a Fermat orbit of gap pairs is equivariantly a punctured residue line**, and the sum of these coordinates over the whole tournament has an exact Ramanujan-sum law. This does not assert a conjugacy of Fermat tournaments with the full Collatz map.

## One orbit, including nonunit gaps

Let \(r=2^k,\ Q=2^r,\ F=Q+1\), and let \(m>1\) be any divisor of \(F\). In a cyclic tournament on \(\mathbb Z/m\), choose exactly one member of each nonzero signed pair \(\{g,-g\}\) as an outward difference. Partition these gap pairs into doubling cycles. Every cycle has length \(r\) and its signed lift has length \(2r\), because for every divisor \(d>1\) of \(m\) the order of \(2\bmod d\) is exactly \(2r\): it divides \(2r\) and \(2^r=-1\) is not \(1\).

For a cycle based at \(g\), the choice bits \(\epsilon_i\in\{-1,1\}\), \(0\le i<r\), give its contribution
\[
 V_g=g\sum_{i=0}^{r-1}\epsilon_i2^i\bmod m .
\]
Before reduction modulo \(m\), the signed sum runs once over the odd integers from \(-(Q-1)\) to \(Q-1\). Modulo \(F\) these are exactly the \(Q\) nonzero residues: their differences are even and strictly between \(-2F\) and \(2F\), so only difference zero can be a multiple of \(F\). The signed shift implementing Frobenius multiplies the sum by 2 because the wrapped bit comes with a minus sign. When \(m=F\) and \(g\) is a unit, this is an actual bijective conjugacy between the orientation bits in that orbit and the punctured line with doubling. If \(g\) has additive order \(d\) in \(\mathbb Z/m\), we are observing the same punctured line after projection: on \(\langle g\rangle\) the count is \(F/d\) at each nonzero point and \(F/d-1\) at zero. In particular this identifies exactly which one-point hole survives reduction, including for nonunit gaps.

## Whole-board distribution and the quotient

Define \(V(D)=\sum_{g\in D}g\bmod m\) for the outward difference set \(D\); it is the sum of the independent orbit contributions. Let \(B=(m-1)/(2r)\), the number of gap-pair orbits. At Fourier frequency \(a\bmod m\) each orbit contributes \(Q\) when \(ag=0\), and \(-1\) otherwise, by the punctured-line model. There are \((\gcd(a,m)-1)/(2r)\) annihilated orbits: they consist of the nonzero members of the kernel of multiplication by \(a\), partitioned into signed orbits of size \(2r\). Hence the exact number of cyclic orientations with \(V(D)=x\) is
\[
  N(x)=\frac1m\sum_{d\mid m}c_d(x)\,
          Q^{(m/d-1)/(2r)}(-1)^{(m-m/d)/(2r)},
\]
where \(c_d(x)=\sum_{(u,d)=1}\exp(2\pi iux/d)\) is the Ramanujan sum. This counts labeled cyclic orientations, not all tournaments. For \(m=F\) prime it simplifies to
\[
 N(0)=\frac{(m-1)^B+(-1)^B(m-1)}m,\qquad
 N(x\ne0)=\frac{(m-1)^B-(-1)^B}m .
\]
The aggregate observer is equivariant, \(V(2D)=2V(D)\). Every nonzero value still has the full Frobenius period \(2r\), including at composite \(m\), whereas zero hides the entire period even though the underlying orientation still has period \(2r\).

Under an affine multiplier \(u\), \(V\) scales by \(u\). For prime \(m\mid F\), such relabelings classify cyclic tournament isomorphisms, by the same Sylow argument as in the Fermat torus entry. Also \(m-1\) need not be a power of two for a proper prime factor. When \(m=F\) is prime the full multiplier action is free, so there are \(N(0)/(m-1)\) unmarked cyclic classes with zero reading and \(N(1)\) others (one representative per nonzero reading in each latter orbit). At order 17 this splits the 16 cyclic classes into **1 zero and 15 nonzero**. At a proper prime factor one may still use the zero predicate, but the free-action division on its zero fiber is not automatic.

## Exact replay

The following direct dynamic program sums one signed representative per gap pair without organizing the bits into Frobenius orbits. It checked every output residue for \(m=3,5,17,257,641\), including the proper factor \(641\mid F_5\).

```js
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
const mu=n=>{let s=1;for(let p=2;p*p<=n;p++)if(n%p===0){
  n/=p;if(n%p===0)return 0;s=-s;
}return n>1?-s:s;};
const phi=n=>{let s=0;for(let a=1;a<=n;a++)s+=+(gcd(a,n)===1);return s;};
for(const [m,r] of [[3,1],[5,2],[17,4],[257,8],[641,32]]){
 let A=Array(m).fill(0n);A[0]=1n;
 for(let j=1;j<(m+1)/2;j++) A=A.map((_,i)=>A[(i+j)%m]+A[(i-j+m)%m]);
 const D=Array.from({length:m},(_,i)=>i+1).filter(d=>m%d===0);
 const Q=2n**BigInt(r),B=(m-1)/(2*r);
 for(let x=0;x<m;x++){
   let S=0n;
   for(const d of D){const z=d/gcd(d,x),c=mu(z)*phi(d)/phi(z),b=(m/d-1)/(2*r);
     S+=BigInt(c)*Q**BigInt(b)*(-1n)**BigInt(B-b);}
   if(S!==BigInt(m)*A[x])throw Error('Fourier/binomial mismatch');
 }
}
```
