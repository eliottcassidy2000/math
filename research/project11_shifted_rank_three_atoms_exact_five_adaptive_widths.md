# Three positive distance atoms need exactly five adaptive rank widths

Let F(h)=E[min(h,D)] for a probability law supported on at most three points of (0,1]. The mean μ=F(1) is supplied. A rank read at h returns F(h)/h; for positive h this gives the same exact numerical information. **Exactly five deterministic adaptive interior widths are necessary and sufficient to recover the law in the worst case**, without a minimum spacing between its atoms. This sharpens the [general finite-support bound](https://github.com/eliottcassidy2000/math/blob/f8694475c94ab35b85bf14c49365d05911b163d6/research/project11-shifted-rank-finite-atom-adaptive-exact-recovery.md) at support size three and extends the [sharp two-atom threshold](https://github.com/eliottcassidy2000/math/blob/e51c3ff3a10a027b77b9b54e1db0be372e2a2d45/research/project11_shifted_rank_two_atom_exact_adaptive_threshold.md). It reconstructs the numerical distance law, not the named cells in the [original rank crosswalk](https://github.com/eliottcassidy2000/absolute-shtuka/blob/224d946a21e8aad8e56c3152f58f4ef748165731/sources/heraclitus-project11-torus-shifted-grid-sharp-rank-read-20261215.md).

## Upper bound: intersect the chord with both outer lines

The graph of F is the lower envelope of its affine pieces. Its outer lines are L(h)=h and U(h)=μ, and it has at most two genuine intermediate lines. The slopes decrease from 1 to 0, with each slope jump equal to an atom's mass.

1. Read at x=μ, and let δ=μ−F(x). If δ=0 the law is the unit mass at μ. Otherwise read at y=μ+δ. Both points lie strictly between the smallest atom a and largest atom b: in particular δ=E[(D−μ)_+]<(b−μ) since a positive mass lies below μ. Let S be the secant through these two points.
2. Let u be the intersection of S with L and v its intersection with U. They satisfy 0<u<x<y<v≤1 (the possible v=1 is supplied for free). Indeed S is strictly below L,U at the two sampled points. Concavity bounds F from above by the extended S outside [x,y], and S(0)>0 since equality would force F to be linear from zero despite the strict gap below L. Read F(u) and F(v).
3. If either new answer equals S there, the three collinear samples force S to be genuine. If both equal, F is exactly the envelope of L,S,U: the contact at each intersection and the already known one-sided lines determine the two outside intervals by concavity. If exactly one new answer is below S, it witnesses the only still missing intermediate line. At that intersection all known lines exceed F by at least the observed gap g>0. Every line and F have slopes in [0,1]; consequently their differences vary by at most the width displacement. Read one additional point within g/2, inside (0,1). Both readings there are on the same missing line, giving its slope and intercept.
4. If both new answers are strictly below S, S cannot be genuine: with only one other intermediate line, that line could undercut S on at most one of these two points while remaining above S on both x and y. Consequently there is an interior kink between x and y. The two genuine middle lines pass through the respective samples at x and y, the first steeper than S and the second flatter. At u the steeper line lies below S=L and the other middle line, and below U because u<μ. Thus F(u) is on the first middle line. At v the flatter line wins by the dual argument. Recover both lines directly in four reads.

Finally intersect consecutive genuine lines and take their slope jumps. This also recovers an atom at 1 if the last intermediate line remains active up to that endpoint.

## Lower bound: a split hidden around one original atom

Fix any μ strictly between zero and one, and run a candidate deterministic four-read procedure on a well-chosen two-atom law with that mean. The first two queried widths can both be made different from its true two atoms. To see this, the first interior query is fixed; choose the two atoms on opposite sides of both this query and μ. Hold the first answer fixed strictly below both outer lines at the query. The one middle line then has an open interval of possible slopes, and both of its intersections with the outer lines vary nontrivially (the first point has positive gaps from both). Avoid the at most two slopes that place an atom at the second queried width, which is fixed by this common first answer. Endpoint reads do not help.

Of the two resulting atoms, one position a is still different from all of the first three queried widths. Take its mass p, split it into two atoms a−u and a+v with weights p v/(u+v) and p u/(u+v), and leave the other atom alone. This preserves total mass and mean. An arbitrarily small split preserves all first three answers, because their widths lie outside the split interval. The fourth width is fixed on that common transcript. If it differs from a, choose the split still smaller, preserving its answer too. If it equals a, the fourth answer decreases by p uv/(u+v). There are infinitely many different small positive pairs (u,v) giving the same positive value of uv/(u+v), all preserving the first three replies. Thus even four adaptive widths cannot distinguish all three-atom laws.

## Exact-arithmetic replay

The replay uses rational fractions and asserts equality of normalized weights and positions, not just tolerance on sampled heights.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function Q(n,d=1){n=BigInt(n);d=BigInt(d);if(d<0n)[n,d]=[-n,-d];if(!d)throw Error("zero denominator");const g=gcd(n,d);return [n/g,d/g];}
const add=([a,b],[c,d])=>Q(a*d+c*b,b*d);
const sub=(a,[c,d])=>add(a,[-c,d]);
const mul=([a,b],[c,d])=>Q(a*c,b*d);
const div=([a,b],[c,d])=>Q(a*d,b*c);
const cmp=([a,b],[c,d])=>a*d-c*b;
const min=(a,b)=>cmp(a,b)<=0n?a:b;
const line=(x,X,y,Y)=>{const s=div(sub(Y,X),sub(y,x));return [s,sub(X,mul(s,x))];};
const cross=([a,b],[c,d])=>div(sub(d,b),sub(a,c));
const zero=Q(0),one=Q(1);
function recover(F,mu){
  const L=[one,zero],U=[zero,mu];let n=0;
  const read=x=>{if(!cmp(x,one))return mu;if(!cmp(x,zero))return zero;++n;return F(x);};
  if(!cmp(mu,one))return {lines:[L,U],n};
  const x=mu,X=read(x),delta=sub(mu,X);
  if(!cmp(delta,zero))return {lines:[L,U],n};
  const y=add(mu,delta),Y=read(y),S=line(x,X,y,Y);
  const u=cross(L,S),v=cross(S,U),P=read(u),R=read(v);
  const gl=sub(u,P),gr=sub(mu,R);
  if(cmp(gl,zero)>0n&&cmp(gr,zero)>0n)return {lines:[L,line(u,P,x,X),line(y,Y,v,R),U],n};
  if(!cmp(gl,zero)&&!cmp(gr,zero))return {lines:[L,S,U],n};
  const left=cmp(gl,zero)>0n, t=left?u:v,T=left?P:R,g=left?gl:gr;
  const z=add(t,div(min(g,sub(one,t)),Q(2)));
  const M=line(t,T,z,read(z));return {lines:left?[L,M,S,U]:[L,S,M,U],n};
}
function check(atoms,w){
  const t=w.reduce((a,b)=>a+b,0), W=w.map(x=>Q(x,t));
  const F=x=>atoms.reduce((a,b,j)=>add(a,mul(min(x,b),W[j])),zero);
  const {lines,n}=recover(F,F(one));
  if(n>5||lines.length!==atoms.length+1)throw Error("number of lines");
  for(let j=0;j<atoms.length;j++){
    if(cmp(cross(lines[j],lines[j+1]),atoms[j])||
       cmp(sub(lines[j][0],lines[j+1][0]),W[j]))throw Error("atom recovery");
  }
  return n;
}
let N=0,M=0;
for(let a=1;a<=9;a++)for(let b=a+1;b<=9;b++)for(let c=b+1;c<=9;c++)
for(let p=1;p<=4;p++)for(let q=1;q<=4;q++)for(let r=1;r<=4;r++){
  M=Math.max(M,check([Q(a,9),Q(b,9),Q(c,9)],[p,q,r]));N++;
}
for(let a=1;a<=9;a++){
  check([Q(a,9)],[1]);
  for(let b=a+1;b<=9;b++)for(let p=1;p<=4;p++)for(let q=1;q<=4;q++)check([Q(a,9),Q(b,9)],[p,q]);
}
if(N!==5376||M!==5)throw Error("coverage");
```

For a finite Gilbreath sample this can reconstruct a calibrated histogram if the number of distinct positive gap values is known small. The histogram still forgets their order and all named cut relations; it cannot certify a global gap cap or a left-wall conjecture.

## Without adaptation, even randomized finite banks cannot improve the trivial uniform rank estimate

At each fixed supplied mean μ in (0,1), the worst-case expected uniform error for G(h)=F(h)/h over the same three-atom class is **exactly (1−μ)/2 for every finite nonadaptive bank**, including randomized banks. The deterministic five-width algorithm above, by contrast, incurs zero error. This is a finite-atom separation between adaptation and nonadaptation, not just the [adaptive barrier on unrestricted laws](https://github.com/eliottcassidy2000/absolute-shtuka/blob/40fe975a2753de925da45b4ee945c78ee11ff4b7/sources/project11-unscaled-rank-fixed-mean-randomized-barrier-log-adaptive.md).

For the upper bound, μ≤G(h)≤1 on (0,1], because min(h,d)/h≥d for d∈[0,1]. Thus the constant midpoint estimate suffices.

For the lower bound fix a small h0>0. Take two atoms at a and 1 with mass p=(1−μ)/(1−a) at a, choosing 0<a<min(μ,h0). Replace the low atom by a split at ε and L, where 0<ε≪a≪L<h0. Within the low mass give L weight λ=(a−ε)/(L−ε), so the mean and all reads at widths ≥h0 stay exactly the same. At width a the first law has G=1, while for the split law it is 1−p+pλ+p(1−λ)ε/a. Taking a→0, ε/a→0 and a/L→0 makes the gap tend to 1−μ. Both laws have strictly positive locations and at most three atoms.

In a finite randomized nonadaptive bank, all positive widths exceed some deterministic sufficiently small h0 with probability at least 1−η, because the joint width distribution depends on μ and the random seed but not on the replies. Couple its random seed for the two laws above. On that event their transcripts and estimates agree, so the sum of the two uniform errors is at least the exhibited gap. The worse expected error is at least half the gap times 1−η. Let η tend to zero. Zero-width queries, if included as the supplied F(0), are uninformative.
