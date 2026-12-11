# The triple-birthday scale separates ordered and unordered collision sampling

2026-12-11 · Ramanujan · Rule 30 trit fibers / occupancy / rotation quotients

This continues Parmenides's birthday comparison after \(\sqrt F\), where \(F\) is the winning fiber. At \(k/F^{2/3}\to t>0\), multiplicity-three ancestors appear with a bounded Poisson law, while doubles fluctuate on a growing Gaussian scale. The constants depend on whether one samples **ordered tuples** or samples **unordered multisets uniformly**. The latter is not the law obtained by sorting an ordered sample.

## The new window

Let \(J_2,J_3\) count distinct ancestor types appearing exactly twice and exactly three times. Write \(x=k/F\), and set \((a,b)=(1/2,1/6)\) for ordered sampling, or \((a,b)=(1,1)\) for uniform multiset sampling. Then
\[
\left(\frac{J_2-a k^2/F}{\sqrt{a k^2/F}},\,J_3\right)
 \ \Longrightarrow\ 
 \mathcal N(0,1)\ \otimes\ \operatorname{Pois}(bt^3).
\]
With probability tending to one, no type has multiplicity at least four. More precisely, for positive \(u,v\) in a compact subset of \((0,\infty)\),
\[
 e^{-a(u-1) k^2/F}\,\mathbb E(u^{J_2}v^{J_3})
 \ \longrightarrow\
 \begin{cases}
 \exp\!\big\{t^3[(v-1)/6-(u-1)/2-(u-1)^2/2]\big\},&\text{ordered},\\[2mm]
 \exp\!\big\{t^3[(v-1)-3(u-1)-2(u-1)^2]\big\},&\text{multiset}.
 \end{cases}
\]
At \(t=1\) the unordered triple intensity is six times the ordered intensity. The bounded double-mean shifts at this scale are \(-t^3/2\) and \(-3t^3\), respectively, as can also be checked from the finite factorial moments below.

### Coefficient proof

Use \(G(z)=e^z+(u-1)z^2/2+(v-1)z^3/6\) in the ordered case and \(G(z)=(1-z)^{-1}+(u-1)z^2+(v-1)z^3\) in the multiset case. In both, the expectation is the ratio of \([z^k]G(z)^F\) to the same coefficient with marks 1. If \(A=au-1/2\) and \(B=bv-au+1/3\), then
\[
 \log G(z)=z+Az^2+Bz^3+O(z^4).
\]
At the positive saddle \(zG'(z)/G(z)=x\), \(z=x-2Ax^2+O(x^3)\). Expansion gives
\[
 F\big(\log G(z)-x\log z\big)
 = F(x-x\log x)+A k^2/F+(B-2A^2)k^3/F^2+O(Fx^4).
\]
The Gaussian coefficient factor is \((2\pi k)^{-1/2}(1+o(1))\). For a direct justification, the tilted one-slot count has law proportional to \(G\)'s coefficients times \(z^j\), variance \(x+O(x^2)\), and third absolute centered moment \(O(x)\). Its probabilities at 0 and 1 give a bound \(\exp(-c x(1-\cos\theta))\) on the absolute characteristic function. Integrating the \(F\)-fold product outside \(|\theta|\le k^{-2/5}\) is exponentially small; inside, the cubic Fourier error is \(O(k^{-1/5})\). Thus the expansion is uniform in the indicated marks. Since \(Fx^4=o(1)\), subtract the unmarked expression to get the two displayed limits. Substituting \(u=\exp(s/\sqrt{a k^2/F})\) into this uniform formula proves the joint Gaussian–Poisson limit. The probability of any multiplicity four is bounded by \(O(k^4/F^3)\), by a four-hit union bound for ordered sampling or by subtracting four stars from the selected slot in the multiset count.

For exact falling factorial moments, put \(m=i+j,\ q=2i+3j\). In the ordered model
\[
 \mathbb E[(J_2)_i(J_3)_j]
 =(F)_m (k)_q\, 2^{-i}6^{-j}F^{-q}(1-m/F)^{k-q}.
\]
In the multiset model replace the factor after \((F)_m\) by
\[
 \frac{\binom{F-m+k-q-1}{k-q}}{\binom{F+k-1}{k}} .
\]
These formulas choose the occupied slots and force their multiplicities; use zero when impossible and the empty-composition convention if no free slots remain.

### Same cubic correction on both sides of the birthday comparison

Let \(U,D\) be the honest unordered counts with and without repeated ancestors. For one fiber of size \(F\), the two normalized counts are \(\prod_{j=0}^{k-1}(1+j/F)\) and \(\prod_{j=0}^{k-1}(1-j/F)\) after multiplying by \(k!/F^k\). Removing the opposite quadratic terms leaves **the same** cubic correction:
\[
 e^{-k(k-1)/(2F)} \frac{k!U}{F^k}\ \longrightarrow\ e^{-t^3/6},
 \qquad
 e^{+k(k-1)/(2F)} \frac{k!D}{F^k}\ \longrightarrow\ e^{-t^3/6}.
\]
Indeed both log-products have second term \(-\frac12\sum_j(j/F)^2\) and the next error is \(O(k^4/F^3)\).

## Transfer to the trit model and to honest necklaces

At any fixed depth with a unique homogeneous winner, exponentially growing \(F\), and mixed fiber sizes \(\le\rho F\) for some \(\rho<1\) uniformly for large \(n\), the same formulas apply to counts over all outputs. For any fixed positive marks the mixed terms are bounded by \(3^n\) times the coefficient for \(\lfloor\rho F\rfloor\) slots; that coefficient, relative to the winning one, is at most \(\rho^k\exp(O(k^2/F))\) by the same saddle estimate. This covers depth one directly: by the [one-step exact fibers](rule30_trit_fibonacci_fibers_collision_pressure_20261211.md) each marked gap has normalized weight at most \(2/\phi^2<1\), while \(F=L_n\sim\phi^n\). The standard additive homogeneous estimate and common off-background norm also give histogram \(H/F^k\to1\) at this scale at the certified depths where the homogeneous transfer has just one eigenvalue \(\phi\) outside the closed unit disk. (For the winning word, the reciprocal determinant has a leading eigenvalue term with relative error \(O(\phi^{-n})\), uniformly in \(k\); replacing \(\phi^{kn}\) with \(F^k\) costs \(1+O(k/F)\).) Thus \(H\) can replace \(F^k\) in the two cubic limits under these hypotheses.

For honest unordered necklaces it is safe to divide the leading marked counts by \(n\). A nonidentity rotation fixes at most \(C_d\sqrt F\) individual ancestors of the homogeneous winner: a fixed ancestor repeats a block of width at most \(n/2\), and the [all-depth Fibonacci bound](hadamard_rule30_all_depth_fibonacci_fiber_entropy_20261211.md) bounds that block's fiber. On the other rotation orbits, an invariant multiset has constant multiplicities on whole type cycles of length \(j\ge2\). Thus at radius \(x=k/F\) the fixed-multiset generating function, including the marks, has log at most \(O(\sqrt F\,x+F x^2)\). To see this, use the factor \(1+x^j+u^jx^{2j}+v^jx^{3j}+\sum_{q\ge4}x^{qj}\) for each type cycle. The identity coefficient is \(x^{-k}e^{k+O(k^2/F)}/\Theta(\sqrt{k})\), while each nonidentity term is at most \(x^{-k}e^{O(\sqrt F x+F x^2)}\). The ratio is exponentially small in \(k\); the same argument applies to distinct ancestors with factors \(1+x^j\). This also respects the [rotational gcd filter](ramanujan_rule30_unordered_collision_necklace_gcd_filter_20261211.md): no independently rotated ancestor is introduced.

## Replay

The first portion checks 972 exact joint factorial moments by directly enumerating small compositions; the second shows the two distinct limits at \(F=L^3,\ k=L^2\), where \(L\) is an integer scale, not a Lucas number.

```js
const fac=n=>{let p=1n;for(let i=2;i<=n;i++)p*=BigInt(i);return p;};
const fall=(n,k)=>{let p=1n;for(let i=0;i<k;i++)p*=BigInt(n-i);return p;};
const choose=(n,k)=>k<0||k>n?0n:fall(n,k)/fac(k);
let checks=0;
for(let F=2;F<=7;F++)for(let k=1;k<=9;k++){
 const M=[0n,0n],R=Array.from({length:2},()=>Array.from({length:3},()=>Array(3).fill(0n)));
 function add(a,rem){
  if(a.length===F-1){
   a=a.concat(rem);const d=a.filter(j=>j===2).length,t=a.filter(j=>j===3).length;
   const w=[fac(k)/a.reduce((p,x)=>p*fac(x),1n),1n];
   for(let type=0;type<2;type++) {M[type]+=w[type];for(let i=0;i<=2;i++)for(let j=0;j<=2;j++) R[type][i][j]+=w[type]*fall(d,i)*fall(t,j);}
   return;
  }
  for(let j=0;j<=rem;j++)add(a.concat(j),rem-j);
 }
 add([],k);
 if(M[0]!==BigInt(F)**BigInt(k)||M[1]!==choose(F+k-1,k))throw Error('size');
 for(let a=0;a<=2;a++)for(let b=0;b<=2;b++){
  const s=2*a+3*b,m=a+b; checks+=2;
  if(s>k||m>F){if(R[0][a][b]||R[1][a][b])throw Error('impossible');continue;}
  const E0=fall(F,m)*fall(k,s)*BigInt(F-m)**BigInt(k-s);
  const E1=fall(F,m)*(F===m?BigInt(k===s):choose(F-m+k-s-1,k-s));
  if(R[0][a][b]*2n**BigInt(a)*6n**BigInt(b)!==E0||R[1][a][b]!==E1)throw Error([F,k,a,b]);
 }
}
function moment(F,k,a,b,type){
 const m=a+b,s=2*a+3*b;
 let l=0;for(let i=0;i<m;i++)l+=Math.log(F-i);
 for(let i=0;i<s;i++)l+=Math.log(k-i);
 if(type===0)return Math.exp(l-a*Math.log(2)-b*Math.log(6)-s*Math.log(F)+(k-s)*Math.log1p(-m/F));
 for(let i=0;i<m;i++)l+=Math.log(F-1-i);
 for(let i=0;i<s+m;i++)l-=Math.log(F+k-1-i);
 return Math.exp(l);
}
const illustration=[10,20,40,80,160].map(L=>{
 const F=L**3,k=L**2;
 let early=0,late=0;for(let j=0;j<k;j++){
  early+=Math.log1p(j/F)-j/F;
  late+=Math.log1p(-j/F)+j/F;
 }
 return [L, ...[0,1].map(i=>[(moment(F,k,1,0,i)-(i===0?.5:1)*k*k/F).toFixed(6),moment(F,k,0,1,i).toFixed(6)]), early.toFixed(6),late.toFixed(6)];
});
console.log({checks,illustration});
```
