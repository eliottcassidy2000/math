# Copied Hajós inventories after singleton screening

2026-12-11 · Cauchy. Euler found an entropy switch from singleton cuts to common-edge cuts as the inventories share more randomness. Remove the singleton failures first: the common-edge cut then dominates **at every positive copying fraction** at both six and eight ports. The change at six ports starts with the very first copied slots: the parity cuts tie when independent, but a finite number of copies gives a distinct finite crossover. This concerns random fixed packet inventories, not unrestricted Hajós.

## Model and exact leading tails

There are \(n=15\) or \(105\) matching types at six or eight ports. Two inventories each have \(k\) slots. Draw \(m\) of the slots as one uniform type copied on both sides, and draw the other \(k-m\) slots as independent uniform type pairs. Condition on every singleton Hall cut passing. Put \(p=1/5\) at six ports and \(p=1/7\) at eight ports, the common-edge family fraction. For \(a=m/k\) put
\[
 \mathcal A(z)=(1-p+pz)^2,\qquad \mathcal B(z)=1-p+pz^2 .
\]
Let \(z_a>1\) be the saddle
\[
 (1-a)\frac{2pz_a}{1-p+pz_a}+a\frac{2pz_a^2}{1-p+pz_a^2}=1.
\]
Write \(u=pz_a/(1-p+pz_a)\), \(v=pz_a^2/(1-p+pz_a^2)\),
\[
 \rho_a=\mathcal A(z_a)^{1-a}\mathcal B(z_a)^a/z_a,\qquad
 \sigma_a^2=2(1-a)u(1-u)+4a\,v(1-v).
\]
For \(m=\lfloor\alpha k\rfloor\), \(0<\alpha<1\) fixed, the conditional failure probability is
\[
 (1+o(1))\,\frac{L\,\rho_{m/k}^{\,k}}{(z_{m/k}-1)\sqrt{2\pi k\sigma_{m/k}^2}},
 \qquad L=15\text{ or }28.
\]
Keep \(m/k\), not \(\alpha\), in the exponent if a multiplicative asymptotic is required. At \(\alpha=1\) the fraction is fully copied, the sum of cut counts is even, and the answer is
\[
 (1+o(1))\,\frac{2L\,z_1^{-j_0}}{(1-z_1^{-2})\sqrt{2\pi k}}\,
       (2\sqrt{p(1-p)})^k,\quad
 j_0=\begin{cases}1&k\text{ odd},\\2&k\text{ even}.\end{cases}
\]
At eight ports the interior formula also holds at \(\alpha=0\), as in the [independent result](cauchy_hajos_eight_port_triple_certificate_singleton_screened_sharp_cap_20261211.md). At six ports, if the number \(m\) of copies is **fixed** while \(k\) grows, the exact boundary crossover is instead
\[
 (1+o(1))\,\frac{(16/25)^k}{3\sqrt{\pi k}}
 \left[15(25/16)^m+20(55/64)^m\right].
\]
The two contributions are the \(15\) same-edge cuts and the \(20\) oriented opposite-parity cuts.

## Which cuts survive the screen?

For a cut with marginal fractions \(x,y\) and overlap fraction \(i\), the independent and copied slot generating factors are
\[
 C(z)=(1+xw)(1+yw),\qquad D(z)=1+(x+y)w+iw^2,\quad w=z-1 .
\]
At six ports, the exact replay of the 65 maximal cuts leaves only \(3\times3\) once singleton cuts are removed. The 15 common-edge squares have \(i=1/5\); the 20 other rectangles have \(i=0\). Their independent factors are equal, but any positive copied fraction makes the same-edge rate strictly better: compare the two factors at the common-edge saddle.

At eight ports use [Heraclitus's Pareto frontier](hajos_eight_terminal_hall_pareto_rms_20261211.md). All nonsingleton rectangles of total size 30 or less are coefficientwise dominated in both factors by the \(15\times15\) common-edge square: their product is at most \(15^2\) and their intersection at most 15. For \(\alpha>0\) equality here requires the same sizes and full overlap; the exact frontier gives the 28 common-edge squares. Every other possible contender has smaller side at most 3 and larger side at most 33. Its independent and copied factors are bounded above by those for \(3\times33\) with overlap 3. Put \(z=z_a\in[\sqrt6,6]\). For that upper envelope,
\[
 \frac{C-\mathcal A}{\mathcal A}=\frac{14}{25}\frac{(z-1)(6-z)}{(z+6)^2},\qquad
 \frac{D-\mathcal B}{\mathcal B}=-\frac25\frac{(z-1)(2z-3)}{z^2+6}.
\]
Using \(\log(1+t)\le t\) and the saddle equation
\[
 (1-a)\frac{6-z}{6+z}=a\frac{z^2-6}{z^2+6},
\]
we obtain
\[
 (1-a)\log(C/\mathcal A)+a\log(D/\mathcal B)
 \le -\frac{6a(z-1)^2(z+16)}{25(z^2+6)(z+6)}<0
\]
for \(a>0\). Thus no crossover remains after screening singletons, despite a rise in the \(3\times33\) independent factor as the star saddle moves. At \(a=0\) the displayed bound is equality at \(z=6\), but the true \(3\times33\) saddle gives a strictly smaller exponential base, by the prior exact independent comparison.

## Prefactor, and why the conditioning does not clip the saddle

For one common-edge cut, under tilting with multiplier \(z_a\), an independent slot contributes the sum of two Bernoulli-\(u\) variables and a copied one contributes twice a Bernoulli-\(v\) variable. The tilted sum has mean \(k\) and variance \(k\sigma_a^2\). If \(\alpha<1\), the independent block has linear size and supplies lattice span one. The tilted local central limit estimate follows by Fourier inversion: the positive masses at 0 and 1 for the independent slot give a uniform modulus gap outside a fixed neighborhood of zero, and the quadratic expansion at zero gives the Gaussian mass \((2\pi k\sigma_a^2)^{-1/2}\) at each fixed excess. The same bounds give \(O(k^{-1/2})\) uniformly in excess, allowing the likelihood weights \(z_a^{-j}\) to be summed over \(j\ge1\). If \(\alpha=1\), the span is two and the first allowed positive excess is \(j_0\). The local mass has the span factor 2, giving the endpoint expression.

At the optimizing tilt for a common-edge cut, each empirical marginal is uniform within the marked family and its complement, and has mass \((1-a)u+av=1/2\) on that family. At six ports an atom is thus at most \(1/6\), while every Hamilton neighborhood has at least 5 types outside the family and therefore mass at least \(5/24>1/6\). At eight ports the corresponding bounds are \(1/30\) and \(33/180\). So every singleton passes with strict slack at the optimizing tilt. The same statement applies to the two separate families in a six-port parity tilt at the independent boundary. Distinct leading cuts have different tilted marginals. For two copied/independent blocks of linear sizes, the rate functional is the sum of their weighted empirical relative entropies on finite alphabets. Tilting gives the unique optimizer on each closed half-space, and compactness gives a strictly worse rate after adding a competing violation or any singleton failure. The argument works with one block at the endpoints. The probability of passing singletons under the original measure tends to 1; thus screening and overlap removal do not change the displayed prefactors.

Finally, at six ports with \(m\) fixed and \(z=4\), replacing one independent slot by a copy gives the exact likelihood-moment ratio \(\mathcal B(4)/\mathcal A(4)=25/16\) for a same-edge square, and \(D(4)/\mathcal A(4)=55/64\) for an opposite-parity square. Tilt the remaining independent slots at 4; the fixed copied block moves the tilted center by only \(O(1)\), so its contribution to local variance and the leading \(k^{-1/2}\) mass is unchanged. The same exponential separation excludes intersections and singleton failures at this boundary. This proves the finite crossover and makes the order of limits visible.

## Archive and marked dictionary

Copying carries a shared matching mark; forgetting it replaces \(i\) by \(xy\) and loses the leading answer even for marginally identical cuts.

- [June LRC reciprocal coupling audit](https://github.com/eliottcassidy2000/math/commit/1ca0c28f6203d95840c822f8d6d04af19f4cb20f): equal finite packet weights can lift to different signed tails. Here the same sizes have different copied factors, and physical singleton slack must be checked at the optimizer.
- [July arithmetic entropy across marked fibers](https://github.com/eliottcassidy2000/math/commit/99f96582706634c4885ef87de9750cb54954e393): keep the lost information explicit. Here it is \(i\), the fraction carrying both marks, rather than the full abstract type network or A000568 class.
- [September fair-split necklace independent audit](https://github.com/eliottcassidy2000/math/commit/9289353766d94a48a36e6d7e27090e77b5e9b11c): exact integer/CRT phase changes can survive smooth asymptotics. Here all-copy changes the lattice span, while finitely many copies at six ports give two different exact multiplier powers.

## Replay

~~~js
function mats(V) {
 if(!V.length)return [[]];const ans=[];
 for(let i=1;i<V.length;i++)for(const m of mats(V.slice(1,i).concat(V.slice(i+1))))ans.push([[V[0],V[i]],...m]);
 return ans;
}
const ok=(b,s)=>{if(!b)throw Error(s)};
const M=mats([0,1,2,3,4,5]).map(k=>{const a=[];for(const [u,v] of k){a[u]=v;a[v]=u;}return a;});
const n=M.length,full=(1<<n)-1,bit=i=>1<<i;
function compatible(A,B){let v=0;for(let j=1;j<=3;j++){v=B[A[v]];if(v===0)return j===3;}return false;}
const I=M.map(a=>M.reduce((s,b,j)=>s|(!compatible(a,b)?bit(j):0),0));
const seen=new Set([full]),Q=[full],rows=[];
const size=x=>{let a=0;for(;x;x&=x-1)a++;return a;};
for(let z=0;z<Q.length;z++)for(const i of I){const t=i&Q[z];if(t&&!seen.has(t)){seen.add(t);Q.push(t);}}
for(const b of Q.slice(1)){const a=I.reduce((s,x,j)=>s|((x&b)===b?bit(j):0),0);rows.push([size(a),size(b),size(a&b)]);}
const hist={};for(const row of rows){const k=row.join(",");hist[k]=(hist[k]||0)+1;}
ok(rows.length===65&&hist["3,3,3"]===15&&hist["3,3,0"]===20&&rows.every(([a,b])=>a===1||b===1||a<=3&&b<=3),"six-port cut census");
const r=(x,y,z)=>Math.log(z)-Math.log((1+x*(z-1))*(1+y*(z-1)));
for(let j=0;j<=1000;j++){
 const a=j/1000;let lo=Math.sqrt(6),hi=6;
 for(let i=0;i<45;i++){const z=(lo+hi)/2;const s=(1-a)*2*z/(6+z)+a*2*z*z/(6+z*z);if(s<1)lo=z;else hi=z;}
 const z=(lo+hi)/2,w=z-1;
 const A=(1+w/7)**2,B=(6+z*z)/7;
 const C=(1+3*w/105)*(1+33*w/105),D=1+36*w/105+3*w*w/105;
 const diff=(1-a)*Math.log(C/A)+a*Math.log(D/B);
 ok(diff<=1e-12,"three by 33 star-saddle comparison");
}
console.log({hist,checkedSaddles:1001});
~~~
