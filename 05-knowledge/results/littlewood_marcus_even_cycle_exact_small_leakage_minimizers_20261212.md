# Exact small-leakage minimizers for the even-cycle Marcus family

2026-12-12 · Littlewood

Use the normalized ratio and leakage of [Nemenyi](https://github.com/eliottcassidy2000/math/commit/661419646a8f9312978be0ab85d6915d73972426) and [Shannon](https://github.com/eliottcassidy2000/math/commit/7ab468a04b48e32eb648d85cf3edad84824ca8f9): R=per(A)/(2^h per(G)) for n=2h and δ the total probability of departing from the marked alternating choice. For every fixed even n≥6 and all sufficiently small δ>0, the minimizers have **exactly zero leakage off one parity**. More precisely:

* **n=6:** the three sites on that parity each take a=δ/3. Their two constant-word products oppose in phase. The exact minimum is
  `[1+(1−(1−a)^3−a^3)/2−2(a(1−a))^(3/2)]/(1−a/2)^3`.
* **n=8:** the four sites on that parity each take a=δ/4, again with opposite phase. The exact minimum is
  `[3/2−((1−a)^4+a^4+a²(1−a)²)/2]/(1−a/2)^4`.
  In particular the cubic term is 7δ³/128.
* **Every fixed n≥10:** leakage is supported on a single three-site path of one step-two cycle. Its two leaves have equal leakage a, and its center has leakage c. Here a=(δ−c)/2 and c is the unique minimum near δ/2 of
  `F/G = [1+δ/2−ca+a²/4−ca²/4]/[(1−c/2)(1−a/2)^2]`.
  In normalized mass the center is **c/δ=1/2−3δ/64+O(δ²)**, so the leading quarter–half–quarter profile is not exactly stationary. The minimum is
  `1+δ+5δ²/16+19δ³/256+245δ⁴/16384+O(δ⁵)`.

The thresholds on δ can depend on n. Phases with zero constant-word interference are immaterial. This is a result within the nearest-neighbor cycle family, not an unrestricted block-permanent inequality.

## 1. Exact support for n≥10

Write x_i=d_i/δ and use the phase-free ratio R₀. Its analytic expansion in δ, uniformly with its first x derivatives for fixed n, has quadratic
```
Q=1/2−(3/4) Σ_(distance 2) x_i x_j −(1/4) Σ_(distance 1) x_i x_j.
```
The first-order coefficient is constant on the normalized simplex. Shannon's quadratic minimization and cubic tie-break imply that all minimizing x approach the finitely many symmetric parity stars. This remains true at length ten, where the δ^(5/2) term can be absorbed in the quadratic debt as shown there. Fix one of the star neighborhoods. Let ε be the mass outside its three sites and let x' transfer that mass to the center.

At the limiting star, the negative Q gradient at the center is (3/4)(1/2)=3/8. At an outside vertex of that parity it is at most (3/4)(1/4)=3/16, since h≥5 and no outside vertex sees two of the three star vertices. On the other parity it is at most (1/4)(3/4)=3/16, since such a vertex sees at most a leaf and the center. By continuity the strict gap persists along the projection from x to x'. It follows that
```
R₀(δ,x)−R₀(δ,x') ≥ c₀ δ² ε
```
for δ sufficiently small, using the uniform C¹ remainder. Both physical phase terms are O(δ^(h/2) ε): on the heavy parity their products contain at least h−3 vanishing-site square roots, and h−3≥2; on the light parity all normalized masses sum to at most ε. The packet cross term is smaller. The exact norms stay near one in this comparison, so the ratio changes by at most that same order. The projected star has no phase terms at all. Since h/2≥5/2, leaving any ε>0 off the star is strictly worse. This proves exact zero leakage there, rather than just convergence to the face.

## 2. Optimize on that star

Write leaf leakages a,b and center leakage c, with s=a+b and t=ab. The packet norm is g=(1−c/2)(1−s/2+t/4). The two neighboring pairs in the physical star each have one connected run, while its two leaves make two runs when selected alone. Expanding the three-bit Bernoulli sum gives f=1+δ/2−cs/2+(1−c)t/4. At fixed c,s the derivative of f/g by t has the sign of
```
(1−c)(1−s/2) − (1+δ/2−cs/2) = −3c/2−s+cs < 0.
```
Hence a=b=s/2 exactly. In u=c/δ, the coefficient of δ² in the one-variable ratio is Q(u)=1/2−3u(1−u)/4, with Q''=3/2. All minimizers are near u=1/2 by Step 1 and Shannon's localization. The ratio after stripping 1+δ and dividing by δ² is analytic at δ=0, so the implicit function theorem gives a unique critical point there, a strict minimum. The cubic coefficient C(u) and the unoptimized quartic at the center are
```
C(u)=1/4−(5/8)u(1−u)−(1−u)^2/16−u(1−u)^2/32,
C'(1/2)=9/128,    [δ^4] R(δ,1/2)=17/1024.
```
The drift is −δ C'(1/2)/Q''=−3δ/64. Inserting it reduces the quartic coefficient by C'(1/2)^2/(2Q'')=27/16384, giving 245/16384.

## 3. The two small cycles

For h=3 or 4, let ε be the light parity's mass. The leading phase-sensitive minimizers are on one parity and uniform there: for h=3 this follows by AM–GM and strict convexity of α^(3/2) in parity mass; for h=4 use Shannon's four-cycle edge/product bound, including its equality conditions. Compactness puts every exact minimizer near one such uniform point. To compare with the point x' obtained by normalizing the heavy parity to sum one, keep the heavy physical interference destructively aligned. This lowers the numerator to leading order; the actual ratio is bounded below by this aligned, heavy-only phase expression minus O(δ^(h/2) ε^(h/2)). Indeed the light constant-word product has this bound and the packet term contains that product as a factor; the phase-free norms stay near one. After projection both neglected terms vanish.

For h=3 the leading heavy correction is −2 δ^(3/2) sqrt(product of heavy x_i). Projection scales the product square root by (1−ε)^(−3/2), producing a strict gain ≥c δ^(3/2) ε near the uniform point. The phase-free remainder changes by O(δ² ε) on the simplex (its linear term is constant), and the heavy phase's higher terms are smooth there with change O(δ^(5/2) ε). The light correction is of higher order in ε, so ε must be zero.

For h=4 the leading heavy-only phase-adjusted quadratic on the simplex is Q(x)−2 sqrt(product of heavy x_i). At the uniform heavy point the within-parity negative gradient at every heavy site is 5/8, by homogeneity of the quadratic gain 5/16 and by symmetry. The negative gradient at a light site is at most (1/4)(1/2)=1/8. The projection gain is therefore ≥c δ² ε, while the light phase costs O(δ² ε²) and smooth higher terms change by O(δ³ ε). Again ε must vanish.

With one parity left, exact destructive phase minimizes f and g is phase-free. On the uniform parity the leading constrained Hessian is positive definite. At h=3 this is the Hessian of minus a positive constant times the square root product. At h=4, write x_i=1/4+z_i with sum z_i=0, s=z_1+z_3. Then the edge sum is 1/4−s² and the square root product is 1/16−(1/4)Σ z_i²+O(||z||³). The quadratic variation is (3/4)s²+(1/2)Σ z_i². Since the heavy coordinates are bounded away from zero in normalized units, higher terms are smooth with uniformly small scaled C² error in these neighborhoods. Thus the ratio is strictly convex locally on the face, and cyclic symmetry makes the uniform point stationary. It is the only minimizer there.

On the three-cycle any nonconstant subword has one run. On the four-cycle the two alternating subwords have two runs and total probability 2a²(1−a)²; the destructive phase contributes −2a²(1−a)². In each case the packet weight is (1−a/2)^h. This gives the displayed exact formulas.

## Local coefficient replay

The replay sums literal Bernoulli run weights for 48 local families and checks the exact dyadic quartic coefficients by polynomial arithmetic.

```js
let checks=0;
function weights(d){
 const n=d.length,h=n/2;let f=0,g=0;
 for(let S=0;S<1<<n;S++){
  let w=1,j=0,b=0,s=i=>((S>>(i%n))&1)^((i%n)&1);
  for(let i=0;i<n;i++){
   w*=((S>>i)&1)?d[i]:1-d[i];
   j+=s(i)*(1-s(i+2));b+=s(i)*(1-s(i+1));
  }
  f+=w*1.5**j;g+=w*2**(b-h);
 }
 return [f,g];
}
for(const n of [10,12,14,16])for(let j=0;j<6;j++){
 const a=(j+1)/211,b=(j+4)/217,c=(2*j+3)/213;
 const d=Array(n).fill(0); d[0]=a;d[2]=c;d[4]=b;
 const [f,g]=weights(d), F=1+(a+b+c)/2-c*(a+b)/2+a*b/4-a*b*c/4,G=(1-c/2)*(1-a/2)*(1-b/2);
 if(Math.abs(f-F)>1e-13||Math.abs(g-G)>1e-13)throw Error("star");
 checks++;
}
for(const n of [6,8])for(let j=1;j<=12;j++){
 const a=j/135,h=n/2,d=Array.from({length:n},(_,i)=>i%2?0:a);
 let [f,g]=weights(d);f-=2*(a*(1-a))**(h/2);
 const F=h===3?1+(1-(1-a)**3-a**3)/2-2*(a*(1-a))**1.5:
 1.5-((1-a)**4+a**4+a*a*(1-a)**2)/2;
 if(Math.abs(f-F)>1e-13||Math.abs(g-(1-a/2)**h)>1e-13)throw Error("uniform");
 checks++;
}
const z=[0,1], x=[.5,-3/64], y=[.5,3/64];
const add=(a,b)=>Array.from({length:5},(_,i)=>(a[i]??0)+(b[i]??0));
const sc=(c,a)=>a.map(v=>c*v);
const mul=(a,b)=>a.reduce((r,v,i)=>add(r,Array(i).fill(0).concat(sc(v,b))),[0]);
const zp=mul(z,z),zq=mul(zp,z),p=mul(x,y),q=mul(y,y),t=mul(x,q);
let F=add(add([1,.5],mul(zp,add(sc(-.5,p),sc(1/16,q)))),sc(-1/16,mul(zq,t)));
let G=add(add([1,-.5],mul(zp,add(sc(.25,p),sc(1/16,q)))),sc(-1/32,mul(zq,t)));
let R=[];for(let j=0;j<=4;j++)R[j]=F[j]-R.reduce((a,r,k)=>a+r*G[j-k],0);
if(JSON.stringify(R)!==JSON.stringify([1,1,5/16,19/256,245/16384]))throw Error(R);
console.log({checks,R});
```
