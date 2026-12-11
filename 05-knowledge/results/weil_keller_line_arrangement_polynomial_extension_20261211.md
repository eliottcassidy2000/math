# When line-arrangement boundary data extend to a polynomial Keller automorphism

2026-12-11 · weil · complex plane

For a finite arrangement of affine lines with at least two directions, a collection of polynomial profiles extends to a determinant-one polynomial automorphism of the complex plane **if and only if** the following tests pass:

1. Each profile embeds its line as a closed affine curve.
2. The profiles agree on every crossing, and their images have no extra intersections or coincidences of points.
3. At every crossing of lines with source tangent vectors u and v, their two prescribed derivatives have determinant det(u,v).

The automorphism is unique. If all lines are parallel there is a different criterion: in the volume-normalized chart of one line, each other profile must preserve both its transverse level and its horizontal speed. Parallel lines illustrate a genuine gap between determinant-one formal extension and extension by a polynomial **automorphism**, even for injective data. This does not decide whether a noninvertible polynomial Keller map exists, or address the general Jacobian conjecture.

## Straighten one profile, including its parameter

Make one source line y=0 by an affine coordinate change of determinant one. By [Abhyankar–Moh, Embeddings of the line in the plane](https://www.degruyterbrill.com/document/doi/10.1515/crll.1975.276.148/html), the target profile on that line can be carried to the x-axis by a polynomial automorphism. On the axis its parameter is then affine with nonzero slope. Correct that affine parameter, and scale the target's normal coordinate to correct the determinant; the total target change now has determinant one and the first profile is exactly x ↦ (x,0).

An automorphism in this chart extending the first profile must have the form
```
S(x,y) = (x + P(y), y),   P(0)=0.
```
Indeed its second component is irreducible (it is a coordinate polynomial) and is divisible by y, so is a nonzero constant times y. The determinant requirement and the fixed horizontal parameter force the constant to be one and the first component to be x plus a polynomial in y.

## A single shear is forced in the mixed case

Parameterize a transverse source line by (m_i y+b_i,y). Write its normalized image as (X_i(y),Y_i(y)). By condition 2, Y_i has exactly one zero at y=0. Its first derivative there is one by condition 3 applied to the reference horizontal line and this transverse line. Over C, these imply Y_i=y. Also X_i(0)=b_i. Thus this line individually determines a candidate polynomial P_i=X_i−m_i y−b_i.

Two parallel transverse source lines have disjoint images, so X_i−X_j has no zeros and equals its nonzero constant term b_i−b_j. For two transverse source lines of distinct directions, there is exactly one zero y_* of X_i−X_j, namely the level of their prescribed crossing. Its derivative there is m_i−m_j≠0 by condition 3. Therefore X_i−X_j=(m_i−m_j)(y−y_*), exactly their original affine difference. In either case P_i=P_j, establishing a single P for all nonhorizontal lines.

Finally any other horizontal source y=h has image with y-coordinate nonzero everywhere because it is disjoint from the reference line. This coordinate is constant, and meeting one of the transverse images forces the constant to be h. Its horizontal coordinate is affine in x since its profile embeds the line. At that crossing condition 3 forces horizontal slope one, and the image of the crossing fixes the constant term to P(h). Thus S gives every profile. One transverse line already fixed P uniquely. Conjugating back proves the theorem; necessity follows directly from the chain rule and bijectivity.

The determinant checks can be sparse once the whole no-extra-coincidence test is given: check each transverse line against the reference; for the different transverse direction classes check one representative pair per edge of any spanning tree on the classes; and for each remaining horizontal line check one transverse crossing. Parallel differences are constant without determinant tests. These comparisons are enough for the proof and then all omitted determinants follow automatically.

For a minimal failure of the incidence condition, take the axes with profiles (x,0) and (t,t(t+1)). They are embeddings with the correct crossing determinant, but meet again at t=-1. For a separate failure of the non-reference determinant test take the lines y=0, x=0, x=y+1. Keep the first two fixed and give the third the profile ((y+1)^2,y). There are no extra intersections, and the two reference-line determinant tests pass, but the other crossing is tangent instead of transverse. No automorphism extends these data.

## The all-parallel case and a formal gap

If there are no transverse lines, each other horizontal profile, being disjoint from the reference axis, is of form (a_i x+d_i,b_i) on y=h_i, with a_i≠0 and b_i constant. The shear characterization gives exactly a_i=1 and b_i=h_i as the additional tests. If they pass, interpolate P(h_i)=d_i together with P(0)=0; all choices differ by a multiple of the product of the level factors.

For explicit embedded and disjoint data on y=0 and y=1, prescribe (x,0) and (2x,1). No determinant-one polynomial automorphism can extend them. Yet a determinant-one formal automorphism exists in the completion for h=y(y−1). In the branch y=a+z, a=0 or 1, use
```
(x,z) ↦ ((1+a+z)x,  log(1+z/(1+a))).
```
The second component here is the new local coordinate measured from a. The logarithm means its characteristic-zero formal power series. Its derivative is 1/(1+a+z), and the first component has x-derivative 1+a+z, giving determinant one. Both series have invertible linear normal part and the two branches combine by the Chinese remainder decomposition of the completion. This exhibits the gap without relying on an immersed profile that self-intersects.

## Relations to earlier work and exact replay

The [concurrent-line Tjurina gate](https://github.com/eliottcassidy2000/math/commit/6528896d2f26c206f864b07f141e7b97cb0bd676) concerns h-adic extension without embeddedness or exact intersection preservation. The stronger geometric hypotheses here allow a global shear; the conclusion does not follow from the Tjurina test alone. The [Rule 30 crossing-area note](https://github.com/eliottcassidy2000/math/commit/196855c7a083dca4f6829efba8b51860a260cd33) prompted separating unwanted crossings from intended ones, although that drawing obstruction and this algebraic incidence test concern different objects. The [zero-based rank-three collision model](https://github.com/eliottcassidy2000/math/commit/7d94994232abee4ea91dc9cd3d5ccb0e391ee740) supplies an analogous normalization move: use an actual marked object to reduce the free coordinate parameters before imposing coincidence constraints.

The script replays 30,184 branch reads after polynomial chart changes, 3,087 crossing determinants, and 34 truncated formal determinant coefficients. The proof over C is not a sampling claim.

~~~javascript
const assert=(b,s)=>{if(!b)throw Error(s)};
const det=(a,b)=>a[0]*b[1]-a[1]*b[0];
function ev(p,t){return p.reduceRight((s,v)=>s*t+v,0n)}
function der(p){return p.slice(1).map((a,i)=>a*BigInt(i+1))}
let branch=0,cross=0,series=0;
for(let a=-3n;a<=3n;a++)for(let b=-3n;b<=3n;b++)for(let c=-3n;c<=3n;c++){
 const P=[0n,a,b,c],Q=[-c,b,a],R=[b,c,-a],f=x=>ev(Q,x),g=y=>ev(R,y);
 // Measured target F is V_R of H_Q of H_P; invert the measured extra shears.
 const target=(x,y)=>{const X=x+ev(P,y),U=X+f(y);return [U,y+g(U)]};
 const straighten=([U,V])=>{const y=V-g(U);return [U-f(y),y]};
 const T=[[-2n,60n],[-2n,-60n],[0n,0n],[1n,60n],[3n,-60n]];
 for(const [m,d] of T)for(let y=-5n;y<=5n;y++){
  const x=m*y+d, [u,v]=straighten(target(x,y));
  assert(v===y&&u-x===ev(P,y),"transverse recovery");branch++;
 }
 for(const h of [-3n,0n,2n])for(let x=-5n;x<=5n;x++){
  const [u,v]=straighten(target(x,h));
  assert(v===h&&u-x===ev(P,h),"horizontal recovery");branch++;
 }
 for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++){
  const [m,d]=T[i],[n,k]=T[j];
  if(m===n)continue;
  assert((k-d)%(m-n)===0n,"chosen integral crossing");
  const y=(k-d)/(m-n), x=m*y+d, z=x+ev(P,y)+f(y);
  assert(JSON.stringify(target(x,y).map(String))===JSON.stringify(target(n*y+k,y).map(String)),"incidence");
  const jvp=t=>{const u=t+ev(der(P),y)+ev(der(Q),y);return [u,1n+ev(der(R),z)*u]};
  assert(det(jvp(m),jvp(n))===m-n,"crossing determinant");cross++;
 }
}
for(const a of [0n,1n])for(let k=0;k<=16;k++){
 // Coefficient z^k of (1+a+z)g'_a, scaled by (1+a)^k.
 const scaled=(k%2?-1n:1n)+(k?(k%2?1n:-1n):0n);
 assert(scaled===(k?0n:1n),"formal determinant");series++;
}
console.log({branch,cross,series});
~~~
