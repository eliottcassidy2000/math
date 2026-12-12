# Logarithmic translation obstruction for the cancelling cubic

The cubic sum with last-coordinate weights $(1,1,-2)$ covers [three eighths of the finite cube](https://github.com/eliottcassidy2000/math/commit/a7df8d3ae2fc72abae328a144bb4293b08da278f), more than the equal-scale entry. Nevertheless it takes logarithmically many arbitrary translations to cover. A fixed menu of $m$ distinct shifts has missed density $(5/8)^m+O_m(p^{-1/2})$. The logarithmic proof does not use an extrapolation of that fixed-menu error. For comparison, [the noncancelling scale classification](https://github.com/eliottcassidy2000/math/commit/8412efcf762385f701ab57c539295b5f1f2b61cd) produces a separate, slightly denser model. These are finite obstructions, not a resolution of [Erdős #1192](https://conjectures.io/problems/erdos1192-erdos-1192).

## The two branch surfaces

Write $(s,t,w)$ for the output moments. The candidate variable $z$ maps to $\phi(z)=-3 s z^2+\tfrac32(s^2-t)z-\tfrac12(s^3-3st)$ on a slice, and gives ordered pairs only when $Q(z)=2t-s^2+2sz-3z^2$ is a square. The discriminant of $\phi(z)-w$ is
\[
 D_0(s,t,w)=-15s^4/4+27s^2t/2+9t^2/4-12s w.
\]
A nonsquare $D_0$ excludes membership, regardless of the two pair tests. This polynomial is absolutely irreducible because it is primitive and linear in $w$ (its constant part modulo $s$ is $9t^2/4$). Its distinct translates cannot be associates. If two were, the top $t^2$ coefficient gives comparison scalar one, the $w$ coefficient fixes the first translation coordinate, the $t$ coefficient then fixes the second, and the remaining term fixes the last. Thus every nonempty product of distinct translated discriminants is square-free. The uniform quadratic-character argument for [the original translation obstruction](https://github.com/eliottcassidy2000/math/commit/3010446ad64f3d54ba1a5048a52d035f4a0e48a7) applies without change: for $m\ll p$, a menu misses at least
\[
 2^{-m}p^3-O(mp^{5/2}+m^2p^2).
\]
In particular a cover needs at least $\tfrac12\log_2 p-\log_2\log_2 p-O(1)$ translations, even for this more densely populated mixed entry.

One can also read the exact fixed-menu density. Put $B=(s^2+3t)/2$ and $C=s(s^2-t)/2$. The image on $Q=0$ is $w=C-Bz$, so the second branch polynomial is
\[
 E=-3(C-w)^2+2sB(C-w)+(2t-s^2)B^2 .
\]
Over the fraction field in $s,t$ it is a linear-coordinate conjugate of the irreducible $Q$, and its leading $w^2$ coefficient is the nonzero constant $-3$, so $E$ is absolutely irreducible in the full coordinates. Its $w$ coefficient is $2s^3-6st$; comparing it under translation, together with the constant leading coefficient, forces all three shifts to vanish. Its degree in $w$ is two versus one for $D_0$, so no translate of one can be associate with a translate of the other. Outside the bounded-degree bad resultant slices, the finite branch points for every translated entry are all simple and disjoint. Each individual geometric group is $(C_2)^2\rtimes S_2$: the candidate cover swaps its sheets, and the two distinct pair-branch values give a single-sheet transposition, whose conjugate generates the other bit. In a tuple of translated entries, inertia is supported one factor at a time, and its normal closure in that factor generates the factor by these two types of inertia. The tuple therefore has product monodromy. For fixed $m$, the [bounded-genus finite-field Chebotarev count](https://doi.org/10.1017/S0004972718000448) gives missed fraction $(5/8)^m+O_m(p^{-1/2})$. This does not upgrade that error uniformly enough to replace the logarithmic estimate above.

## Exact branch replay

Check the two discriminants against direct image sets on every slice with $sB\ne0$ in five prime fields, making 187,796 comparisons.

~~~js
let checks=0;
for(const p of [11,17,23,31,53]){
 const mod=x=>(x%p+p)%p, i2=(p+1)/2;
 const squares=new Set(Array.from({length:p},(_,i)=>mod(i*i)));
 for(let s=0;s<p;s++)for(let t=0;t<p;t++){
  const roots=new Set(),pair=new Set();
  const B=mod(i2*(s*s+3*t)), C=mod(i2*s*(s*s-t));
  if(!s||!B)continue;
  for(let z=0;z<p;z++){
   const w=mod(-3*s*z*z+3*i2*(s*s-t)*z-i2*(s**3-3*s*t));
   roots.add(w);
   if(mod(2*t-s*s+2*s*z-3*z*z)===0)pair.add(w);
  }
  for(let w=0;w<p;w++){
   const D=mod(-15*i2*i2*s**4+27*i2*s*s*t+9*i2*i2*t*t-12*s*w);
   const E=mod(-3*(C-w)**2+2*s*B*(C-w)+(2*t-s*s)*B*B);
   if(roots.has(w)!==squares.has(D)||pair.has(w)!==(E===0))throw Error("branch");
   checks++;
  }
 }
}
return checks;
~~~
