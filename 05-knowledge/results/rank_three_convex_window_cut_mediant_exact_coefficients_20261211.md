# A cut and a Stern–Brocot tree give exact small-window coefficients

The [Gauss-coordinate ball calculation](https://github.com/eliottcassidy2000/math/commit/bd9df580b31bd00048f9c7657fdf141aed720eaf) suggests a different unfolding that handles any symmetric convex window and makes rationality automatic for rational polytopes. For the three-dimensional cube, conditional on at least two primitive directions, the chances of at least three and four are **5/14** and **53/378**. These differ from the ball’s 1/2 and 1/6. The method gives a finite rational-polytope calculation at every fixed cutoff and does not sample rare lattices.

## Pick one outside gap

Let K be centrally symmetric convex with interior, and cut it by any fixed nonzero linear functional h. Put K₊=K∩{h>0}. On Haar lattices there is almost surely no short lattice vector in h=0, by Siegel. In a primitive rank-two plane with at least two short directions in RK, take their positive-h representatives. The first and last rays in that open half-plane are unique. Equivalently their pair u,v has no short direction in the complementary cone spanned by u and −v. An interior direction of that complementary cone, negated if necessary, would be positive-h and outside the interval between the first and last rays.

Adjacent short rays of a symmetric convex window form a basis of their primitive plane. Indeed if primitive u and −v do not, a nonzero lattice point in their fundamental parallelogram and its complement sum to u−v. One of the two points lies in the triangle conv(0,u,−v). Primitivity of the two rays puts that point strictly between them, and convexity puts it in RK. Replacing it by its primitive representative contradicts adjacency. Conversely for a basis u,−v, any interior lattice point has form a u−b v with positive integers a,b. If it lies in RK, so does u−v: it is the convex combination of a u−b v, u, and −v with coefficients 1/(a+b−1), (b−1)/(a+b−1), and (a−1)/(a+b−1). Thus the exterior-gap test is exactly **u−v not in RK**. Each occupied plane is counted twice by ordered positive-h frames, once for each order.

The [primitive-frame Siegel formula](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/jlms.12830) now gives the exact coefficient for the expected number of occupied planes:

    a₂(K) = [1/(2ζ(r)ζ(r−1))] ∫_(K₊×K₊) 1_(u−v not in K) du dv.

The expression is independent of the cut, because each plane supplied precisely two ordered frames. In rank three, if RK lies in a Euclidean ball of radius less than one, three independent short vectors are impossible by the determinant bound. Thus Pr(N_K(R)≥2)=R⁶ a₂(K) exactly. In r≥4 the same method gives the coefficient of R^(2r), with error O_K(R^(3r)): whenever three independent directions are present, charge each counted plane to an independent short triple by appending one short vector outside that plane. The first pair remembers the plane, so the independent-triple bound controls the overcount. The same argument below applies to any fixed cutoff.

## Count interior rays by a finite mediant test

In the positive cone between u and v, every interior primitive lattice direction is a positive coprime pair in this basis. The first test is u+v∈K. If present, split into the two cones with endpoint bases (u,u+v) and (u+v,v), and repeat. A missing mediant rules out its entire cone, by the same convex-combination argument. The unimodular mediant recursion is the Stern–Brocot enumeration of all positive coprime pairs, by subtractive Euclid. Every tested direction that succeeds adds precisely one short ray, regardless of other branches.

For a cutoff k≥2 there need only be k−2 successful nodes. Their ancestors must succeed, so the criterion is the union over the finitely many rooted binary subtrees of size k−2 of the tests “all their mediants lie in K”. Depth at most k−2 suffices. In particular:
* N≥3 means u+v∈K.
* N≥4 means at least one of 2u+v,u+2v is in K; its parent then lies in K automatically.

Replace the integrand in a₂ by the product of the exterior-gap test and the desired interior criterion to obtain a_k(K). For rational polytopes and a rational cut the domain is a finite Boolean combination of rational polyhedra in 2r coordinates. It has rational volume by triangulation, so 2ζ(r)ζ(r−1)a_k(K) is rational. In rank three under the small-window condition, the full tail coefficients are exact, not just small-R asymptotics. The cube calculation below checks k=2,3,4.

## Cube constants and a mark consequence

Use K=[−1,1]³ and h(u)=u₁. For any finite family C of tests |a u_i+b v_i|≤1, let A₊(C) be its area in [0,1]² and A(C) its area in [−1,1]². The difference bound is automatic in the cut coordinate and separates in the other coordinates. Thus the integral with the exterior gap and C in all coordinates is

    I(C)=A₊(C) · [A(C)² − A(C∪{difference ≤1})²].

The k=2,3,4 integrals are 7, 5/2 and 53/54 respectively; divide by 7 for conditional tails. Exact polygon clipping below gives these rational numbers.

Once two short rays exist in a plane, the exterior pair is its primitive basis. Thus the small-window event that a cyclic mark catches every short ray and there are at least two rays has probability exactly c₂ p^(−2m) a₂(K)R⁶ in rank three, with c₂=(1−p^(2−r))/(1−p^(−r)), as in the [primitive-plane mark calculation](https://github.com/eliottcassidy2000/math/commit/d912b15a211a2fe821206785704b76c18818c255). For the cube this supplies the constant 7/(2ζ(3)ζ(2)) before the mark factor. This is distinct from the [covariogram single-root correction](./late_digit_convex_window_covariogram_double_log_20261211.md) and from the cubic large-k tail. It uses an exterior cut, not the entire count of short pairs, so large-count cusps do not overcount the exact small thresholds.

## Exact replay

```js
const a=(function(){

const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,R=(a,b=1n)=>{if(b<0n){a=-a;b=-b;}const g=gcd(a,b);return [a/g,b/g];};
const add=([a,b],[c,d])=>R(a*d+b*c,b*d), neg=([a,b])=>[-a,b], sub=(a,b)=>add(a,neg(b)), mul=([a,b],[c,d])=>R(a*c,b*d),div=([a,b],[c,d])=>R(a*d,b*c);
const plus=(p,q)=>[add(p[0],q[0]),add(p[1],q[1])], scale=(p,t)=>p.map(x=>mul(x,t));
function area(lo, constraints){
 let P=[[lo,lo],[1,lo],[1,1],[lo,1]].map(z=>z.map(v=>R(BigInt(v))));
 for(const [x,y] of constraints)for(const s of [1,-1]){
  const f=([a,b])=>sub(add(mul(R(BigInt(s*x)),a),mul(R(BigInt(s*y)),b)),R(1n));
  const Q=[];
  for(let i=0;i<P.length;i++){const a=P[i],b=P[(i+1)%P.length],A=f(a),B=f(b);
   const inside=A[0]<=0n,j=B[0]<=0n;
   if(inside)Q.push(a);
   if(inside!==j)Q.push(plus(a,scale(plus(b,scale(a,R(-1n))),div(A,sub(A,B)))));
  }P=Q;
 }
 let q=R(0n);for(let i=0;i<P.length;i++){const a=P[i],b=P[(i+1)%P.length];q=add(q,sub(mul(a[0],b[1]),mul(a[1],b[0])));}
 return mul(q,R(1n,2n));
}
function I(C){let a=area(0,C),b=area(-1,C),d=area(-1,[...C,[1,-1]]);return mul(a,sub(mul(b,b),mul(d,d)));}
const w=I([]),v=I([[1,1]]),u=sub(mul(R(2n),I([[2,1]])),I([[2,1],[1,2]]));
return [w,v,u,div(v,w),div(u,w)].map(a=>a.join("/"));
})();
if(a.join(",")!=="7/1,5/2,53/54,5/14,53/378")throw Error(a);
console.log(a);
```
