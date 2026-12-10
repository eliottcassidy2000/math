# Additive mixing of the quartic graft norm gauges
2026-12-10 · Lagrange

The [norm-gauge trace calculation](https://github.com/eliottcassidy2000/math/blob/419be0d5ca95940a2aec51f7ad927df50c37b090/05-knowledge/results/chan_pak_graft_norm_clock_zero_shadow_20261210/OVOIDS.md) isolates the tangent reading at one gauge. That same anisotropy has a clean additive consequence: for two independent uniform states from **different** full gauges, their sum is closer to the uniform state than it is for two states from the same gauge, by a factor of order \(p\). Arbitrary sequences of full gauges admit an exact Fourier law, with a balanced scheduler optimal for squared error. The underlying semiprimitive cyclotomic association scheme is classical (see [van Dam](https://link.springer.com/content/pdf/10.1023/A%3A1018628204156.pdf)); the point here is the mixing and scheduling interpretation in the graft chart. Addition here is on the field-model state space; it is not asserted to be a literal tournament operation or a substitute for membership in a smaller time subgroup.

Let \(F=\mathbb F_{p^4},E=\mathbb F_{p^2}\), \(p\) odd, and \(C_c=\{x\ne0:N_{F/E}(x)\in c\mathbb F_p^\times\}\), with \(c\in E^\times/\mathbb F_p^\times\). Set \(r=p-1\), \(\kappa=r(p^2+1)\), \(V=p^4\), and let \(F_c\) denote the indicator of \(C_c\). Write \(\mathbf1\) for the constant function and \(\delta_0\) for point mass. With unnormalized convolution,
\[
\begin{aligned}
 F_c*F_d &=r^2(\mathbf1-\delta_0)+r(F_c+F_d), &&c\ne d,\\
 F_c*F_c &=(r^2+r)\mathbf1+(2r-p^2)F_c+(rp^2-r^2)\delta_0 .
\end{aligned}
\]
In particular the mixed-gauge sum never vanishes, has \(r(r+1)\) witnesses on its two input gauges, and \(r^2\) witnesses on every other nonzero output. The same-gauge sum has only \(p-2\) witnesses on its input gauge but \(r(r+1)\) on each other nonzero gauge, and \(\kappa\) at zero.

### Proof from the trace planes

For a nonzero frequency \(a\), each projective point of the norm ovoid contributes \(p-1\) to the unnormalized character sum if \(\operatorname{Tr}(ax)=0\), and \(-1\) otherwise. The trace plane is tangent to \(C_{[N(a)]^{-1}}\) and meets every other gauge in a conic. Consequently
\[
 \widehat F_c(a)=r-p^2\mathbf1_{\{[N(a)]=c^{-1}\}},\qquad
 \widehat F_c(0)=\kappa.
\]
Comparing the product of these spectra at zero and on each nonzero dual gauge proves both convolution formulas. For a set \(J\) of \(m\) gauges, summing over its ordered pairs also gives
\[
 F_J*F_J=m(mr^2+r)\mathbf1+(2mr-p^2)F_J+(mrp^2-m^2r^2)\delta_0,\qquad F_J=\sum_{c\in J}F_c.
\]
The right side counts two-step additive paths in the union graph for any choice of \(J\), not only consecutive norm classes.

### A two-step gap and an exact schedule rule

Divide the pair convolution by \(\kappa^2\). For equal input gauges the only deficit compared with uniform is on the input gauge. For distinct input gauges the only excess is on the two input gauges. Summing these signed masses gives the exact total variation distances:
\[
\begin{aligned}
 \mathrm{TV}_{\mathrm{same}}&=\kappa/V-(p-2)/\kappa=p^{-1}+O(p^{-2}),\\
 \mathrm{TV}_{\mathrm{different}}&=2\big[p/(p^2+1)-\kappa/V\big]=2p^{-2}+O(p^{-3}).
\end{aligned}
\]
This distinguishes additive mixing of full state vectors from the earlier one-trace regularity.

For \(t\) independent steps with any prescribed singleton gauge sequence let \(n_c\) be the counts of appearances. Put \(a_0=1/(p^2+1)\), \(\beta=1-p^2/r<-1\). The sum law \(\mu\) has Fourier value \(a_0^t\beta^{n_c}\) on every nonzero frequency of norm class \(c^{-1}\). In particular the squared error relative to uniform in chi-square normalization is
\[
 V\sum_x(\mu(x)-1/V)^2=\kappa a_0^{2t}\sum_c |\beta|^{2n_c}.
\]
Strict discrete convexity shows that it is minimized exactly when the \(p+1\) counts differ by at most one: moving a step from an overrepresented class to a class at least two below decreases the sum. This holds even after all gauges have been used, and no claim of optimizing TV at general \(t\) is needed. An exact real-space formula is available as well: write \(h_c=a_0^t\beta^{n_c}\), \(H=\sum_c h_c\). The discrepancy at zero is \(\kappa H/V\); at \(x\in C_c\) it is \((rH-p^2h_c)/V\). This follows by Fourier inversion using the same dual gauge spectrum. It retains the alternating signs erased by chi-square.

### Direct replay

The following quadratic-tower replay directly adds every ordered pair within each tested pair of gauges and checks all output counts, without a trace character calculation. It verifies 100,371 gauge-pair/output entries across \(p=3,5,7\).
```js
function replay(p){
 const mod=x=>(x%p+p)%p, sq=new Set(Array.from({length:p},(_,x)=>mod(x*x)));
 let e=1;while(sq.has(e))e++;
 const emul=([a,b],[c,d])=>[mod(a*c+e*b*d),mod(a*d+b*c)];
 const E=Array.from({length:p*p},(_,i)=>[i%p,Math.floor(i/p)]);
 const key=([a,b])=>a+p*b, squares=new Set(E.map(x=>key(emul(x,x))));
 const nu=E.find(x=>!squares.has(key(x)));
 const inv=x=>{for(let y=1;y<p;y++)if(mod(x*y)===1)return y;throw Error("zero");};
 const G=Array.from({length:p**4},(_,i)=>{
   const a=E[i%(p*p)], b=E[Math.floor(i/(p*p))];
   const C=emul(a,a), D=emul(nu,emul(b,b));
   return C.map((x,j)=>mod(x-D[j]));
 });
 const label=G.map(([x,y],i)=>i===0?-1:x?mod(y*inv(x)):p);
 const r=p-1, k=r*(p*p+1), by=Array.from({length:p+1},()=>[]);
 for(let i=1;i<label.length;i++)by[label[i]].push(i);
 if(by.some(v=>v.length!==k))throw Error("class size");
 const add=(a,b)=>{let c=0;for(let j=1;j<p**4;j*=p){
   c+=j*mod(a%p+b%p);a=Math.floor(a/p);b=Math.floor(b/p);
 }return c;};
 for(let i=0;i<=p;i++)for(let j=i;j<=p;j++){
   const C=new Uint32Array(p**4);
   for(const a of by[i])for(const b of by[j])C[add(a,b)]++;
   for(let w=0;w<C.length;w++){
     const h=label[w], expected=i===j
       ?(w===0?k:r*r+r+(h===i?2*r-p*p:0))
       :(w===0?0:r*r+(h===i||h===j?r:0));
     if(C[w]!==expected)throw Error([p,i,j,w,C[w],expected]);
   }
 }
 return (p+1)*(p+2)/2*p**4;
}
console.log([3,5,7].map(replay));
```
