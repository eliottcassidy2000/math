# Optimal 3–5–15 padding for the equal-mass heat near-alias

In the square-port heat model with **no growing blocks**, compare the fixed residues of two signatures: five size-3 blocks versus three size-5 blocks. Both have 15 sites. Give both sides a common padding of \(T\) sites in blocks of sizes 3, 5, and 15. This optimizes a specific equal-mass near-alias, not every pair of heat signatures. The optimum uniform exponential camouflage rate per padding site is
\[
\gamma=\frac{A(U+V)}{2A+V-W}=0.3603037079\ldots ,
\]
where
\[
A=\log 2,\quad
U=-\log\frac{2+\cos(2\pi/5)}3,\quad
V=-\log\frac{2+\cos(4\pi/5)}3,\quad
W=-\log\frac{2+\cos(2\pi/15)}3.
\]
Use mass fractions
\[
 (X,Y,Z)=\frac{1}{2A+V-W}(V-W,A,A)
       =(0.39221235\ldots,0.30389382\ldots,0.30389382\ldots)
\]
at 3, 5, and 15. With integer-rounded block counts the separation is \(\Theta(e^{-\gamma T})\), as a uniform upper bound for all translated returns at all times \(\tau\ge\tau_0>0\) and a matching lower bound for the supremum over any fixed nondegenerate time interval. The lower bound already holds for the **unshifted two-coordinate** return. By comparison, padding this same residual trade solely by 15-blocks gives rate \(W=0.02924158\ldots\) as in the [original equal-mass obstruction](https://github.com/eliottcassidy2000/math/blob/d9bba9b44db373700b00499035fd28cecb0ebcb9/05-knowledge/results/nemenyi_translated_heat_exponential_precision_20261212.md).

## Reduction to three masses and four frequencies

By the [sparse square law](https://github.com/eliottcassidy2000/math/blob/66822edf4b5a9f259ebd70d1fadb794969f79047/05-knowledge/results/ramanujan_sparse_tournament_heat_mark_inverse_20261212.md), at matched phase \(a\in(\mathbb Z/15)^\times\) the difference of the pre-Gaussian Fourier coefficients is, writing indices \(u,v\) for \(au,av\) modulo 15,
\[
 \Delta(u,v)=(F_3(u,v)^{15}-F_5(u,v)^{15})
             F_3(u,v)^{TX}F_5(u,v)^{TY}F_{15}(u,v)^{TZ},
\qquad
 F_d(u,v)=\frac{1+\cos(2\pi u/d)+\cos(2\pi v/d)}3.
\]
The exponent \(TX\) is a multiple of 3, \(TY\) of 5, and \(TZ\) of 15. All three axis factors \(f_d(r)=F_d(r,0)\) are positive. For any fixed \(u\), \(|F_d(u,v)|\le f_d(u)\): a positive value is bounded by setting the other cosine to one; a negative value has magnitude at most \(1/3\). The residual difference vanishes when both coordinates are multiples of 15, and is nonzero at every nonzero axis class modulo 15 because \(f_3(r)=f_5(r)\) would require \(r/3\equiv\pm r/5\bmod1\). Thus its maximum magnitude is, up to absolute constant factors independent of the masses, governed exactly by the worst axis class.

At \(r\equiv\pm5\), both \(f_3,f_{15}\) are \(1/2\) and \(f_5=1\). At \(r\equiv\pm3\) the negative logs are \(0,V,U\); at \(r\equiv\pm6\) they are \(0,U,V\). At the unit residues \(f_3=1/2\), and both other factors are largest simultaneously at \(r=\pm1\). So the rate for any allocation \(X+Y+Z=1\), all nonnegative, is precisely the minimum of
\[
 A(X+Z),\quad VY+UZ,\quad UY+VZ,\quad AX+UY+WZ .
\]
For arbitrary distinct odd primes \(p,q\), the residual swap of \(q\) size-\(p\) blocks for \(p\) size-\(q\) blocks similarly yields a finite linear program: common masses at \(p,q,pq\), with one negative-log constraint for each nonzero axis class modulo \(pq\). This general statement is for translated returns; the unshifted argument below uses the specific optimal constraints for 3 and 5.

## Exact dual certificate, not a numerical optimum

Set
\[
Q=\frac{2A-U-W}{U+V},\qquad R=\frac{U-W}{V-U},\qquad \nu=\frac1{1+Q}.
\]
Here \(Q>R>0\); for instance elementary cosine and logarithm estimates give \(0.69<A<0.70\), \(0.26<U<0.27\), \(0.92<V<0.93\), and \(0.02<W<0.04\), more than enough. Weight the second, third, and fourth constraints by \(\nu(Q-R)/2,\nu(Q+R)/2,\nu\), respectively. They sum to one, and their weighted expression is exactly \(\nu A(X+Y+Z)=\gamma\). The displayed allocation equalizes those three constraints and satisfies the first, since \(A>U+W\). Thus the optimum is attained. Rounding the three counts separately changes each mass by only \(O(1)\), so is harmless in the exponential estimates.

## Unshifted returns do not improve this exponent

The translated upper bound follows by summing the Gaussian factors, uniformly for \(\tau\ge\tau_0>0\). To prove the lower bound even without translation, it is enough to extract the three axis classes \(1,3,6\) used by the dual. At every phase \(a\), choose an inert prime \(q\equiv3\bmod4\) with \(aq\equiv1\bmod15\); for classes \(3\) and \(6\) use radii \(3q\) with \(aq\equiv1\) or \(2\bmod5\), respectively. One can choose from \(31,47,19,7,23,11,43,59\), which meet all unit residues modulo 15. Such radii \(r\) have four and only four lattice points at squared radius \(r^2\), all on the axes: every prime dividing \(r\) is inert in the Gaussian integers, so reducing a sum of two squares modulo it and iterating forces both coordinates to be divisible by \(r\). Consequently each of these three heat-shell coefficients equals four times the desired axis coefficient.

The pre-Gaussian difference is periodic on \((\mathbb Z/15)^2\), so its unshifted heat curve belongs to one finite-dimensional space independent of the padding. Each shell-coefficient functional on this space is well defined: an identically zero heat curve has all shell coefficients zero, by analyticity and successive extraction of the least exponential as time tends to infinity. It is therefore bounded for the sup norm on any fixed interval of positive length. In particular at least one of the three axis coefficients, each observable via this norm, is \(\gtrsim e^{-\gamma T}\) for any allocation by the dual bound. For the optimal allocation even the full translated curve is \(\lesssim e^{-\gamma T}\). There is no lower bound here at every individual critical time.

## Sampling consequence and scope

For the optimal allocation, the sampled pre-Gaussian law on \((\mathbb Z/15)^2\) tends to uniform exponentially because a positive fraction of sites are from 15-blocks. Its two candidates have coefficient separation \(\Theta(e^{-\gamma T})\) in the finite Fourier transform, and both probability masses are bounded below uniformly. The Kullback–Leibler divergence is \(O(e^{-2\gamma T})\) by the finite chi-squared bound. Thus constant-success distinction of the two known signatures requires \(\Omega(e^{2\gamma T})\) independent samples, even if arbitrary post-smoothing is used: convolution by the Gaussian is a common channel and cannot increase information. Conversely at any fixed positive time an axis Fourier statistic yields \(O(e^{2\gamma T})\) samples by estimating its bounded cosine expectation, since the witnessing frequency is bounded independently of \(T\). These are limiting-law sample complexities, not finite-board error bounds.

This differs from the [minimum single padding-size problem](https://github.com/eliottcassidy2000/math/blob/b61b9b44db373700b00499035fd28cecb0ebcb9/05-knowledge/results/fermat_equal_mass_count_heat_camouflage_minimal_padding_20261212.md): the residual trade and allowed padding types are fixed here, and the objective is the sharp exponential rate. Genuine aliases with growing families are not separated.

Three archive prompts for the proof: [October difference families](https://github.com/eliottcassidy2000/math/blob/88e05efe1afc7eb10297bc28e88240e198c3bacc/05-knowledge/results/difference_families_20261004.md) keep composition and the retained labels separate; this suggests multiplying common factors before optimizing. The [weighted tail envelope](https://github.com/eliottcassidy2000/math/blob/c8d28ce0b577856c45a4e3febfa36428eff85bab/05-knowledge/results/weighted_tail_20261022/README.md) suggests proving a max–min with a weighted certificate rather than trusting a grid search. The [cubic theta packet archive](https://github.com/eliottcassidy2000/math/blob/c8d28ce0b577856c45a4e3febfa36428eff85bab/05-knowledge/results/grh_s3_cubic_theta_dual_packet_variance_20261210.md) distinguishes retained packets after theta grouping; here the selected pure shells make the lower bound work without translations. No hypotheses from those other models are imported.

## Replay

The finite checker evaluates all nonzero mod-15 frequency types, enumerates a mesh of padding allocations as a sanity check, and checks the pure-axis shells at all phases by exact integer counts. The dual proof, not the numerical mesh, certifies optimality.

```js
const ok=(x,m)=>{if(!x)throw Error(m)};const mod=(x,n)=>((x%n)+n)%n;
const f=(j,d)=>(2+Math.cos(2*Math.PI*j/d))/3,F=(x,y,d)=>(1+Math.cos(2*Math.PI*x/d)+Math.cos(2*Math.PI*y/d))/3;
const A=Math.log(2), U=-Math.log(f(1,5)), V=-Math.log(f(2,5)), W=-Math.log(f(1,15)), X=(V-W)/(2*A+V-W), Y=A/(2*A+V-W), K=(U+V)*Y;
let residues=0,padding=0,shells=0;
for(let x=0;x<15;x++)for(let y=0;y<15;y++)if(x||y){const r=x||y;for(const d of [3,5,15])ok(Math.abs(F(x,y,d))<=f(r,d)+1e-12,"axis control");const p=[3,5,15].map(d=>Math.abs(F(x,y,d)));ok(p[0]**X*p[1]**Y*p[2]**Y<=Math.exp(-K)+1e-12,"rate");residues++}
for(let i=0;i<=256;i++)for(let j=0;i+j<=256;j++){const x=i/256,y=j/256,z=1-x-y,t=Math.min(A*(x+z),V*y+U*z,U*y+V*z,A*x+U*y+W*z);ok(t<=K+1e-12,"dual");padding++}
const p=[31,47,19,7,23,11,43,59];for(const a of [1,2,4,7,8,11,13,14])for(const u of [1,3,6]){const r=u===1?p.find(v=>mod(a*v,15)===1):3*p.find(v=>mod(a*v,5)===u/3);ok(mod(a*r,15)===u,"axis phase");let count=0;for(let x=-r;x<=r;x++){let yy=r*r-x*x,y=Math.round(Math.sqrt(yy));if(y*y===yy)count+=y?2:1}ok(count===4,"pure shell");shells++}
console.log({rate:K,X,Y,residues,padding,shells});
```
