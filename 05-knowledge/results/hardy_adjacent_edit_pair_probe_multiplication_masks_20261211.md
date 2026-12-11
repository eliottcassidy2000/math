# Pair probes of the surviving hole process are finite differences of modular multiplication masks

2026-12-11 · Hardy. Extends [Heraclitus's adjacent-hole projection](https://github.com/eliottcassidy2000/math/commit/12609d96b48fc3fbb7b09e3db1a6e5a0f6e419ee) from distance one to all distances and the whole spectrum seen by pair probes. The chain throughout is the canonical adjacent edit on n sites, with fixed hole count 2≤k≤n−2, conditioned to stay there forever. This concerns neither the one-power endpoint law nor rank changes.

Let A_h(H)=Σ_x 1_H(x)1_H(x+h), with site arithmetic modulo n. These are directed displacement counts; in particular the antipodal distance, when present, counts each undirected pair twice. Let F(H)=|Σ_(x∈H) exp(2πix/n)|²−1 be the unit stationary slow shape mode. Then
     
    <A_h,F> = (2/n)[cos(2πh/n)−cos(2πkh/n)]
            = (4/n)sin(π(k+1)h/n) sin(π(k−1)h/n).
     
A probe is blind to the slow mode precisely when (k−1)h=0 or (k+1)h=0 mod n. The number of blind residues, **including h=0**, is
     
    gcd(n,k−1) + gcd(n,k+1) − gcd(n,k−1,2).
     
Thus nonzero distances on a prime cycle are all visible. On a 2-power cycle with even k no nonzero distance is blind; with odd k the two annihilator subgroups are nested and their union is the larger one. For example (n,k)=(12,5) has eight blind residues: the union of multiples of 2 or 3. The formula also distinguishes the projection coefficient from its autocovariance amplitude, which is its square. Over all h the squared coefficients sum to 4/n, except at k=n/2 where the sum is 6/n, by cosine orthogonality.

## Exact two-excitation readout

Use the orthonormal Fourier wedges and centered ground block G of the [adjacent-edit Doob transform](https://github.com/eliottcassidy2000/math/commit/83669af94d47f3d1ac76cd2bb5cbd50b6ce1a5d3). Under the ground-state isometry the stationary mean is the ground coefficient. After subtracting it, a pair probe sees **only** wedges differing from G by exactly two occupied frequencies. Write a,b for the two removed frequencies and c,d for the inserted ones, with c+d=a+b mod n. Orient the new wedge by putting c and d into the former slots of a and b respectively; they need not be in sorted order. Its coefficient in A_h is
     
    (2/n)[cos(2πh(c−a)/n)−cos(2πh(d−a)/n)].
     
Reversing the wedge orientation reverses the coefficient. This is valid also when the shifts coincide with their negatives or when the Fourier labels are half-integral; only differences are in the arguments.

**Proof.** Write p_j=Σ_(x∈H) exp(2πijx/n). Fourier inversion gives A_h=(1/n) Σ_j cos(2πjh/n)|p_j|². Multiplication by p_j raises one wedge frequency by j, summing over all choices. Multiplication by p_(-j) lowers one. No more than two frequencies can change and one nontrivial change cannot preserve momentum. For a target wedge with two changes, the matching a→c,b→d uses shift ±(c−a), with positive sign in the stated orientation. The crossed matching uses ±(d−a) and has just one added transposition. Each matching contributes in two ordered ways; when j=−j these are two separate terms within the same product. Both inserted slots are outside G, so the intermediate wedges for these matchings never vanish. This proves the coefficient formula. For the slow mode the same-side shift is 1 and the crossed shift has magnitude k. Its blindness follows from cosine equality, equivalently (k−1)h=0 or (k+1)h=0. Intersections of the two multiplication kernels are counted by gcd(n,k−1,k+1). Tone and amplitude are separate: a blind pair statistic may relax by other modes.

More generally, for any two target displacements h,h′ the stationary cross-covariance at lag t is the sum over these two-change wedges of the product of their two coefficients times the corresponding Doob eigenvalue to the power t (conjugating the eigenvalues if the time or clockwise convention is reversed). Conjugate wedges pair to a real quantity. Therefore even a bank of all pair distances has zero linear visibility into every excitation of order three and higher. This is a statement about two-point observables, not the information in a full hole set or in nonlinear combinations of the read bank.

## Numerical cross-check

884 displacement/rank checks and 65,268 stationary configurations through n=15. The check of the slow overlaps is numerical; the modular vanishing and the determinant expansion above are exact.

```js
const pi=Math.PI,gcd=(a,b)=>b?gcd(b,a%b):a;let checks=0,sites=0;
for(let n=4;n<=15;n++)for(let k=2;k<=n-2;k++){
 const sum=Array(n).fill(0);let mass=0;
 function scan(H,j,w){
  if(H.length===k){
   let X=0,Y=0;const set=new Set(H);
   for(const x of H){X+=Math.cos(2*pi*x/n);Y+=Math.sin(2*pi*x/n);}
   const F=X*X+Y*Y-1;
   for(let d=0;d<n;d++)sum[d]+=w*F*H.filter(x=>set.has((x+d)%n)).length;
   mass+=w;sites++;return;
  }
  for(let x=j;x<=n-k+H.length;x++){
   let v=w;for(const y of H)v*=4*Math.sin(pi*(x-y)/n)**2;
   scan([...H,x],x+1,v);
  }
 }
 scan([],0,1);
 let zeros=0,norm=0;
 for(let d=0;d<n;d++){
  const v=sum[d]/mass,z=2/n*(Math.cos(2*pi*d/n)-Math.cos(2*pi*k*d/n));
  const blind=(d*(k-1)%n===0||d*(k+1)%n===0);
  if(Math.abs(v-z)>1e-9||(Math.abs(z)<1e-12)!==blind)throw Error([n,k,d,v,z]);
  zeros+=+blind;norm+=z*z;checks++;
 }
 if(zeros!==gcd(n,k-1)+gcd(n,k+1)-gcd(n,gcd(k-1,2))||Math.abs(norm-(2*k===n?6:4)/n)>1e-10)throw Error("profile");
}
console.log({checks,sites});
```
