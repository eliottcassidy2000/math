# Several factors move the prime-split staircase to a higher power scale

Lagrange, 2026-12-11. The [two-factor Gaussian window](https://github.com/eliottcassidy2000/math/blob/d60d2042ffcde84cd14b77622260db9bf4c1f99e/05-knowledge/results/fermat_erdos52_shared_support_uniform_gaussian_window_20261211.md) and [two-factor marked Bessel staircase](https://github.com/eliottcassidy2000/math/commit/2fb2455383dff552401bc2eb1b2bc7404358a453) extend to a fixed number \(m\) of labeled factors. The critical split-depth scale is now \(r^m\), not \(r^2\). The limiting staircase conditions \(m\) independent Poisson counters to agree, or to have a specified vector of differences when the support deficits are kept. This is a multiplicity computation for an abstract split model and for fixed prime-power exponents, not the general sum–product conjecture.

## Split alphabets

There are \(t\) labeled primes in the product. At each prime choose a nonempty subset of the \(m\) factors using it; a specific subset of size \(j\) has \(w_j\) possible labeled choices. Each factor can use at most \(r\) primes. Let \(B(t)\) count the labeled splittings. The class includes both
\[
 w_j=L^{j-1}\quad\text{and}\quad
 w_j=\binom{L-1}{j-1}.
\]
The second is the actual number of ways to split a prime of exponent \(L\) among a fixed subset of \(j\) positive-exponent factors. More generally suppose \(w_j\sim c_j L^{j-1}\) for fixed \(c_j>0\), and \(L=L_r\to\infty\). Define the tilt \(x\in(0,1)\) by
\[
 \sum_{j=1}^m\binom mj w_j x^j=1 .
\]
This gives an independent law on prime subsets, \(\Pr(S)=w_{|S|}x^{|S|}\). Write \(\rho=\Pr(i\notin S)\) for the common omission probability. Dominance of the full subset gives
\[
 x\sim c_m^{-1/m}L^{-(m-1)/m},\qquad
 \rho\sim a_m L^{-1/m},\quad a_m=c_{m-1}c_m^{-(m-1)/m}.
\]
Each specific single omission has probability \(\rho(1+o(1))\), and any two simultaneous omissions have probability \(O(L^{-2/m})\). For the actual exponent-splitting alphabet \(a_m=(m-1)/((m-1)!)^{1/m}\); for the box alphabet \(a_m=1\).

Let \(A_i\) count primes absent from factor \(i\), and \(D_i=r-(t-A_i)\) denote its unused budget. Tilting gives the exact relation
\[
 x^{mr}B(t)=\mathbb E\!\left[x^{\sum_iD_i}\mathbf1_{\{D_i\ge0\ \forall i\}}\right].
\]
The support counts and the word count are different reads; the tilted law only enters through this identity.

## Critical regime: the synchronized Poisson law with marks

If \(L/r^m\to\lambda\in(0,\infty)\), put \(\tau=a_m\lambda^{-1/m}\). For each fixed integer \(s\ge0\) at \(t=r+s\),
\[
 x^{mr}B(r+s)\longrightarrow
  e^{-m\tau}\frac{\tau^{ms}}{(s!)^m}.
\]
If prime counts \(t\) are sampled proportionally to \(B(t)\), then \(t-r\) converges in total variation to the common value of \(m\) independent \(\operatorname{Poisson}(\tau)\) variables conditioned to agree. The maximum multiplicity is \(x^{-mr}\) times the largest displayed mass, up to \(1+o(1)\); a noninteger \(\tau\) gives the unique maximizing offset \(\lfloor\tau\rfloor\) for all large \(r\). At a positive integer \(\tau\), only \(\tau-1,\tau\) can be optimal, and a finer expansion is needed.

Indeed, at fixed \(t=r+s\) the counts \(A_i\) converge jointly to independent Poisson variables: one-trial single omissions have means \(\tau/t+o(1/t)\), while omission of two or more contributes \(o(1/t)\). The tilt discards all positive deficits at total cost at most \(x=o(1)\) at fixed \(s\). For \(t<r\) the normalized weight is at most \(x^{m(r-t)}\). For \(t\ge r\), the event of all nonnegative deficits requires total omissions at least \(ms\), and the total omission count has uniformly bounded exponential moments for \(t\le mr\) (the only possible prime counts). Thus the positive tail is dominated by a summable geometric sequence in \(s\). These bounds give the total-variation and maximizing claims without assuming independent counters at finite size.

More generally fix a deficit vector \(\mathbf d\in\mathbb Z_{\ge0}^m\), and define
\[
 Z_{\mathbf d}=\sum_{s\ge-\min_i d_i}\ \prod_{i=1}^m
                  \frac{\tau^{s+d_i}}{(s+d_i)!}.
\]
Under the joint word count across all \(t\), the probability of **exactly** this deficit vector is
\[
 (1+o(1))\,x^{\sum_i d_i} Z_{\mathbf d}/Z_{\mathbf 0}.
\]
Conditional on it, the limiting law of \(t-r\) has the corresponding summand of \(Z_{\mathbf d}\) as its unnormalized mass. This is the law of independent Poisson counters constrained to the prescribed differences \(d_i-d_j\), with a common translation \(s\), not a product of independent geometric deficits. Proof: in the exact tilt identity the mark contributes the constant \(x^{\sum_i d_i}\) at every \(t\) and the remaining event is \(A_i=s+d_i\). The same exponential tail bound applies after canceling the marked tilt, with only finitely many possible negative offsets. For instance all deficits equal to one allow offset \(-1\) with positive conditional limiting mass \(\big(\sum_{k\ge0}\tau^{mk}/(k!)^m\big)^{-1}\).

## Before the staircase: a uniform Gaussian limit

If \(L\to\infty\) and \(L=o(r^m)\), let \(\kappa=r\rho\to\infty\) and \(t_0=r/(1-\rho)\). Uniformly for bounded \(u=(t-t_0)/\sqrt\kappa\),
\[
 B(t)=x^{-mr}(2\pi\kappa)^{-m/2}
             \big(e^{-m u^2/2}+o(1)\big).
\]
The largest multiplicity is asymptotic to \(x^{-mr}(2\pi\kappa)^{-m/2}\), every maximizing \(t=t_0+o(\sqrt\kappa)\), and the law obtained by sampling \(t\) proportionally to \(B(t)\) converges after centering/scaling to a normal of variance \(1/m\). In this regime, for any fixed deficit vector \(\mathbf d\), its probability is asymptotic to \(x^{\sum d_i}\) and its conditional \(t\) profile has the same normal limit.

Here is the uniform local estimate underlying these claims. A one-trial omission vector has the zero atom of mass \(1-O(\rho)\) and each coordinate unit atom of mass \((1+o(1))\rho\). Pairing these atoms in the squared characteristic function bounds its modulus by \(\exp[-c_m\rho\sum_i(1-\cos u_i)]\) across the unit torus. Its covariance is \(\rho(I+o(1))\), and the centered third moments are \(O_m(\rho)\). Fourier inversion, rescaling by \(\sqrt{t\rho}\), gives the Gaussian local limit uniformly in the lattice address and in \(r/2\le t\le mr\): Taylor remainders on compact scaled regions are \(O((t\rho)^{-1/2})\), and the torus bound controls the tails. The same estimate gives local upper \(O_m(\kappa^{-m/2})\) for either half of the primes. Plugging \(A_i=t-r\) gives the displayed profile; positive deficit weights are uniformly \(O_m(x\kappa^{-m/2})\) after summing the geometric tilt at a fixed \(t\).

For summability over \(t\), a local event whose one coordinate has displacement \(z\) from its mean has probability at most \(C\kappa^{-m/2}\exp[-c\min(z^2/\kappa,z)]\). Split the trials into two halves; one must have coordinate displacement at least \(z/2\). Apply a binomial tail bound to that half and the uniform local-density upper bound to the other. In the tilted sum, if total deficit is at most half the displacement \(|(1-\rho)(t-t_0)|\), this bound applies with \(z\) comparable to that displacement. Otherwise the geometric tilt pays an exponentially small tail in the displacement; the local-density bound still applies. The range \(t<r/2\) is negligible by the deterministic deficits \(D_i\ge r-t\). These bounds justify integration of the local profile, and the same argument applies after fixing a marked deficit vector. They also rule out maximizers outside \(t_0+o(\sqrt\kappa)\).

For \(m=3\), the transition is at depth comparable to \(r^3\) and the critical peak weights are proportional to \(\tau^{3s}/(s!)^3\). The underlying mechanism is literal: at that scale missing one factor is rare enough to survive on a Poisson clock, while a prime missing two factors disappears in the limit.

## Finite count audit

The BigInt code audits 900 combinations of alphabet, support cap and union size across two, three and four factors (57,330 reachable cap vectors). It checks the two-factor case against the direct trinomial, and both uncapped and disjoint endpoints independently. The limiting claims use the probability bounds above, not numerical extrapolation.

```js
function calc(m,r,t,E,kind){
 const weights=[];
 for(let s=0;s<=m;s++){
  let b=1n;for(let j=1;j<s;j++)b=b*BigInt(E-j)/BigInt(j);
  weights[s]=kind==="split"?b:BigInt(E)**BigInt(Math.max(0,s-1));
 }
 const J=[];for(let mask=1;mask<(1<<m);mask++){
  const bits=Array.from({length:m},(_,i)=>Number(!!(mask>>i&1)));
  J.push([bits,weights[bits.reduce((a,b)=>a+b,0)]]);
 }
 const pow=Array.from({length:m},(_,i)=>(r+1)**i);
 let D=new Map([[0,1n]]);
 for(let k=0;k<t;k++){
  const F=new Map();
  for(const [code,n] of D)for(const [v,w] of J)if(v.every((b,i)=>!b||Math.floor(code/pow[i])%(r+1)<r)){
   const a=code+v.reduce((s,b,i)=>s+b*pow[i],0);F.set(a,(F.get(a)??0n)+n*w);
  }
  D=F;
 }
 const total=[...D.values()].reduce((a,b)=>a+b,0n);
 return {total,D,weights};
}
function audit(){
 let cases=0,points=0;
 for(let m of [2,3,4])for(let r=1;r<=4;r++)for(let E of [4,5,9,28,97])for(const kind of ["split","box"]){
  for(let t=1;t<=m*r;t++){
   const Q=calc(m,r,t,E,kind),sum=Array.from({length:1<<m},(_,a)=>a).slice(1).reduce((acc,v)=>Q.weights[v.toString(2).replaceAll("0","").length]+acc,0n);
   if(t<=r&&Q.total!==sum**BigInt(t))throw Error('uncapped');
   if(t===m*r&&Q.total!==[...Array(t)].reduce((x,_,i)=>x*BigInt(i+1),1n)/([...(Array(r))].reduce((x,_,i)=>x*BigInt(i+1),1n)**BigInt(m)))throw Error('disjoint cap');
   if(m===2){
    let alt=0n,fac=i=>Array.from({length:i},(_,k)=>BigInt(k+1)).reduce((a,b)=>a*b,1n);
    for(let a=0;a<=t;a++)for(let b=0;a+b<=t;b++){
     let c=t-a-b;if(a+c<=r&&b+c<=r)alt+=fac(t)/(fac(a)*fac(b)*fac(c))*Q.weights[2]**BigInt(c);
    } if(alt!==Q.total)throw Error('direct trinomial');
   }
   cases++;points+=Q.D.size;
  }
 }
 return {cases,points};
}
console.log(audit());
```
