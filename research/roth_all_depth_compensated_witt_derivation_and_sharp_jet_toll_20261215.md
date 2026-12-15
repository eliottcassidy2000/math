# The compensated Roth derivation has the same sharp toll at every Witt depth

[Shannon's first-depth compensation](https://github.com/eliottcassidy2000/math/blob/40d6f39b85cbbfa7464b50313a4ae4c0375a58b1/research/absolute_shtuka_roth_compensated_axis_derivation_exact_weight_toll_20261215.md) costs κ/p, even with both first donor digits retained. The same bound holds simultaneously at every higher digit. Below order p the jet bound is sharp on the full graph for a split binomial; at order p a different operator, the p-curvature, isolates a genuine higher donor motion.

## All-depth construction

Use p-typical Witt vectors X,Y,Z of a common finite length n over k=F_p, coordinate heads x,y,z, and the polynomial graph Z=F(X,Y) for an integral homogeneous binary form of degree d<p. Write f for its reduction and g=x f_x(x,y). Give X_i,Y_i normalized weights p^(i−1), and Z_i weight p^(i−1)(d−κ), with 0≤κ≤d. For the undiscounted grading put κ=0. These are the balanced comparison weights in depth-two units. At source depth n, multiply all displayed weights and tolls by p^(2−n), or by λp^(2−n) when the additional common scale λ is present.

With ε²=0, send X to X+[εx], leave Y fixed, and send Z to Z+[εg]. The brackets are Teichmüller vectors. This is a graph endomorphism over the dual numbers: the Witt element [εx] has square zero, and in its product with F_X(X,Y) every digit beyond the head is multiplied by (εx)^(p^i)=0. Thus F(X+[εx],Y)=F(X,Y)+[εg]. All digits are still free away from the graph. Taking the coefficient of ε gives a derivation D preserving its ideal and both input prefix ideals (X_0,…,X_i), (Y_0,…,Y_i), hence their powers. Individual higher input digit ideals need not be preserved.

For any Witt coordinate vector T translated by [εb], put δ_i=D T_i. Then
```
δ_0=b
δ_i=−Σ_{0≤j<i} T_j^(p^(i−j)−1) δ_j.
```
Indeed first differentiate the integral universal ghost relation for T+[tb] at t=0 in characteristic zero. For i>0 the right-hand derivative is zero; each left term has the factor p^i. Divide by p^i *before* reducing mod p to obtain the formula. See [Kedlaya's Witt vector notes](https://kskedlaya.org/prismatic/sec_Witt.html) for the underlying universal operations. Both X and Z follow this recurrence, with b=x and b=g respectively. At i=1 it gives exactly the compensated formula, and at i=2 it gives (T_1^(p−1)T_0^(p−1)−T_0^(p²−1))b.

Each summand of D X_i has weight at most that of X_i. Each summand of D Z_i has weight at most wt(Z_i)+κ/p: the recipient exponent times wt(Z_j) is exactly wt(Z_i)−wt(Z_j). Thus the same toll works at every depth without zeroing any donor. On ordinary heads D is x∂_x. For 1≤j<p let J_j=D(D−1)…(D−j+1)/j!. It preserves the same ideals, acts as x^j ∂_x^[j] on heads, and raises weight by at most jκ/p.

## Exact lower bound against every presentation

Assume f does not divide g^j, as for f=x^d−y^d, 2≤d<p. Apply J_j to Z_0^j. The graph restriction is x^j ∂_x^[j](f^j), whose residue mod f is g^j: in the Leibniz formula a term avoiding an undifferentiated f must differentiate each factor precisely once. Suppose there were a presentation below weight jd/p. Pass to its undiscounted homogeneous piece of degree jd/p, which is legitimate because the integral Witt graph is homogeneous for the undiscounted grading (multiply X,Y by [t], and Z by [t^d]). No Z_i for i>0 can occur in that piece, since jd<pd. Every monomial must contain the discounted variable Z_0, or else its weight is jd/p. Consequently the graph value would be divisible by f, a contradiction. Since the input has weight j(d−κ)/p, the exact toll of this operator on the graph is jκ/p. This extends the [raw-head lower bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3442448f2d8f36f8f1a83b190d7fdc17a94aecac/sources/fermat-roth-binomial-fixed-jet-and-discount-tax.md) to presentations allowing all higher digits. It holds also for κ=0, with the same argument excluding a negative shift.

## A genuine higher direction at j=p

The characteristic-p p-curvature E=D^p−D is a derivation, kills the ordinary heads, and preserves the marked ideals. On first input digits E X_1=x^p and E Y_1=0 because D X_1=−x^p and D(x^p)=0. Hence on the graph E Z_1=g^p, by the [first higher graph identity](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M75506.lean#L99-L116). Its toll is at most κ by composition and exactly κ for f=F=x^d−y^d, p odd. To check sharpness in degree d, a presentation of g^p below d must contain Z_0 or Z_1. Set the two donor tails to zero *only in the lower-bound argument*: Z_0 gives f and Z_1 gives the binomial carry, also divisible by f (the integral numerator vanishes at x^d=y^d). Hence that presentation cannot give g^p mod f. Constructing E itself uses the full donors. Moreover g^p is a unit at every x-unit point for this binomial, including its simple unit roots; this is nonvanishing of the graph direction, not of a terminal row. This shows how to produce a first higher motion with *zero ordinary head motion* rather than trying to define a divided jet with denominator p!.

## Source boundary and replay

This is a graph and marked-ideal certificate. It does not show that the bounded multipliers in [M10391](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M10391.lean#L35-L68) pay jκ/p or κ, or that a repaired terminal row evaluates nontrivially at the selected prime. In particular, an ambient shift is not a stage membership certificate. In parallel, [Shannon's bounded transport](https://github.com/eliottcassidy2000/math/blob/9cea62b27c13ba40dd456decc56ee6eb65b2ef1d/research/absolute_shtuka_roth_all_depth_graph_derivative_bounded_membership_transport_20261215.md) proves that the same D fixes the whole Witt difference, and transports the bounded recursion with explicit ordinary and weighted increases; it does not assert slack at the released caps. Its upper allowance for E follows by p iterations, but the exact graph lower bound above prevents hoping for a smaller universal weighted allowance on binomials. The next source test is whether a particular bounded presentation realizes the zero-head E motion with both original cutoffs. Compare the [short adapted frame](https://github.com/eliottcassidy2000/math/blob/9776edabd799ad7dd1f66637c8d4bd113fd3cc93/research/roth_first_witt_carry_short_adapted_frame_at_actual_address_20261215.md): that repairs the ordinary slope read by changing axes, while E leaves both heads unchanged and pays for a different, higher read. Relevant neighboring distinctions are the [axis jet discount atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c3047f0d491980aac39303f25d6f5ef795139502/abstract-concepts/diagonal-jet-versus-discounted-graph-budget.md), [exact Newton repair geodesics](https://github.com/eliottcassidy2000/each-problem/commit/234a381f09e00ca19f33a073957805771062b023), [affine cross-coset degree translation](https://github.com/eliottcassidy2000/translations/commit/dd92257df3f261a7644e894edd4fbd543b158b6d), and the [fractional-cover obstruction to a named deterministic report](https://github.com/eliottcassidy2000/absolute-shtuka/blob/940dcf72a8fc1e9ebba6b7106b2e170877a914b2/notes/overlapping-carry-disclosure-downset-lp-integrality-gap.md). The last connection concerns a limit of transport arguments, not an algebra-to-entropy theorem.

This replay uses integer ghost addition at t=p and extracts the linear term mod p. It checks 432 input/form choices, 2,976 input/output digit comparisons, including depth four and a mixed-term form.
```js
console.log((()=>{
let cases=0, coords=0, last=[];
for(const P of [3n,5n,7n]) {
const n=P===7n?3:4, mod=(a)=>((a%P)+P)%P, q=Array.from({length:n},(_,i)=>P**BigInt(i));
const gh=v=>q.map((h,i)=>v.slice(0,i+1).reduce((a,b,j)=>a+q[j]*b**q[i-j],0n));
const from=h=>{let v=[];for(let i=0;i<n;i++){let t=h[i]-v.reduce((a,b,j)=>a+q[j]*b**q[i-j],0n);if(t%q[i])throw Error("ghost");v.push(t/q[i]);}return v};
const translate=(v,t)=>from(gh(v).map((a,i)=>a+t**q[i]));
const tang=(v,g)=>{let d=[mod(g)];for(let i=1;i<n;i++)d.push(mod(-d.reduce((a,b,j)=>a+v[j]**(q[i-j]-1n)*b,0n)));return d};
const compare=(a,b,u)=>{for(let i=0;i<n;i++){if((a[i]-b[i])%P||mod((a[i]-b[i])/P)!==u[i])throw Error("tangent");coords++;}};
for(let k=0;k<48;k++) {
const k0=BigInt(k), x=q.map((_,i)=>(k0*BigInt(i*3+1)+BigInt(i+1)+(k0/7n)*BigInt(i+2))%P), y=q.map((_,i)=>(k0*BigInt(i*2+3)+BigInt(i*i+2)+(k0/3n)*BigInt(i+1))%P);
for(let deg=2n;deg<P;deg++) {
const f=(v,w)=>from(gh(v).map((h,i)=>h**deg+w[i]**deg+h*w[i]**(deg-1n)));
const xd=translate(x,P*x[0]), Y=gh(y), z=f(x,Y), zd=f(xd,Y);
const g=x[0]*(deg*x[0]**(deg-1n)+y[0]**(deg-1n));
compare(xd,x,tang(x,x[0]));compare(zd,z,tang(z,g));cases++;
}
}
last.push([String(P),n]);
}
return {cases,coords,last};
})());
```
