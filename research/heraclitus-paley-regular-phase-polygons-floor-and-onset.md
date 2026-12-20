# Joint floors and onset for regular locked phase polygons

Extend [Gauss's square–triangle calculation](https://github.com/eliottcassidy2000/math/blob/73219c47a4a065c6a6ddc9c0c5dfd0a76fd6e40c/research/gauss-paley-locked-square-triangle-joint-floor.md) to any collection of independent regular polygon phase blocks. Each block consists of cosines of one uniform angle plus the equally spaced angles of its polygon. Radius means half the range of all options. This is the abstract phase model; in particular it does not assert that these locked blocks occur in a split Paley fiber.

## Only the largest polygon of each parity controls the floor

Let 2m be the largest even size and r the largest odd size (r≥3). Put β=π/(2m), h=π/r, c=cos β. A regular even block produces a symmetric interval [−E,E], where E=cos U for U uniform on [0,β]. A regular odd block has positive and negative extremal magnitudes cos θ and cos(h−θ), with θ uniform on [0,h]. This follows by measuring the angle from the nearest vertex to angle zero: because r is odd, its nearest vertex to angle π is then at the complementary distance in that half-cell. Thus compatibility with a prescribed interval [−A,B] is equivalent to E≤min(A,B) in the even case, and to arccos A+arccos B≤h in the odd case (for the values here A,B lie in [0,1]). The largest sizes impose the strictest respective inequalities. Blocks have arbitrary independent phases, so all weaker compatibility conditions can be met simultaneously.

To minimize A+B set α_1=arccos A, α_2=arccos B. Each is in [0,β], and their sum is at most h. Cosine decreases and is concave on this range, so use the largest permitted sum and concentrate it at an endpoint of the feasible segment. The exact floor is
```
β>h:           R0=(1+cos h)/2
h/2<β<h:       R0=(cos β+cos(h−β))/2
β≤h/2:         R0=cos β.
```
The missing equality β=h cannot occur with odd r and integer m. With no even block use the first formula; with no odd block use the minimum c. Strict joint penalty against both individual floors occurs exactly when r/2<m<r. In particular the square–triangle value is the m=2,r=3 case.

## Exact leading mass near the floor

Let k copies of the largest even block and l copies of the largest odd block be present, all independent, with k,l≥1. The following coefficients concern those largest blocks; multiply by the independent fitting probabilities of all smaller blocks as specified below. Write s=sin β. As ε→0+:

* **Odd dominates (β>h).** The exponent is l, with coefficient 2·[2/(h sin h)]^l·(1−h/β)^k.
* **Even dominates strictly (β<h/2).** The exponent is k, with coefficient [1/(β sin β)]^k·(1−2β/h)^l.
* **Genuine mixed case (h/2<β<h).** Set a=h−β, u=sin a, d=s−u, and J=2s/(u d). The exponent is k+l and its coefficient is
```
2 · (βs)^(−k) · h^(−l) · [k!l!/(k+l)!] ·
J · (2s/d)^k · (2/u)^(l−1).
```
* **Critical equality (β=h/2, equivalently m=r).** The exponent is again k+l, but the coefficient is
```
(βs)^(−k) · (hs)^(−l) · 2^l · [1+l/(k+1)].
```
At the symmetry tie the limiting interval is centered and has only one center in the folded odd coordinate. For one block of each kind, hexagon plus triangle has floor √3/2 and onset coefficient about 21.88538. The mixed coefficient must not be extrapolated to this boundary.

### Onset proof

The density of E at c is 1/(βs), and the odd coordinate has density 1/h. In the odd-dominated regime all largest odd blocks must choose the same orientation near one endpoint of [0,h], otherwise one gives an extremum near +1 and another near −1. Their positive endpoints vary only quadratically, and the other endpoint moves at speed sin h. Each of the l angles can vary over length 2ε/sin h to leading order. There are two orientations; all even blocks may lie anywhere below cos h, a positive-probability interval. In the strictly even regime each E must be at most c+ε, while each odd block may range over the positive-length angle interval [β,h−β]. Contributions from outside those limiting fit regions are smaller order.

In the mixed case, by reflection all odd blocks are near a, or all are near h−a. Use the first orientation, and scale the even increments above c as εx_j and the angular increments as εv_i. Let x=max x_j, z=min v_i and Z=max v_i. The scaled full-width increment is max(x,sZ)−u z to leading order: the positive extremum of the odd blocks is cos a−εu z and its height stays strictly greater than the even endpoint. Thus the region is x_j≥0, x_j≤2+u z, Z≤(2+u z)/s. Mark which v_i is minimal (l choices outside null-set ties), and integrate its value z between −2/u and 2/d. The remaining l−1 angles have interval length (2−dz)/s. The total volume for one orientation is
```
l ∫_(−2/u)^(2/d) (2+uz)^k ((2−dz)/s)^(l−1) dz.
```
Mapping z affinely to [0,1] gives J times the powers in the formula and the beta integral. The constraints localize all increments at scale ε, so Taylor replacement and rescaling have a vanishing relative error.

At critical equality all phases localize at θ=h/2 and the two extrema move in opposite directions with equal speed s. Scale the even increments above c by ε and let their maximum be x; scale the odd angle increments by ε/s, writing t_i. The width constraint is x≤1, all t_i in [−(2−x),2−x], and max t_i−min t_i≤2. For l marked points in this interval the volume at fixed x is 2^l[1+l(1−x)], obtained by integrating the leftmost point and then the interval of length at most two for the others. Integrate against k x^(k−1) dx on [0,1], which is the derivative of the volume of the even cube. This gives the critical coefficient after restoring the two phase densities.

For any smaller even block with half mesh β' the fitting multiplier for the limiting interval [−A,B] is max(0,1−arccos(min(A,B))/β'). For a smaller odd block with half mesh h' it is max(0,1−(arccos A+arccos B)/h'). These also give the multipliers for extra sign pairs and, with singleton fit probability (arcsin A+arcsin B)/π, singleton options. Reflection does not change any multiplier. This recovers Gauss's square–triangle coefficient and its 1/2 and 2/3 multipliers.

### Numerical check for one largest block of each parity

Condition on the odd angle folded to [0,h/2]; for half-width R, require cos θ+cos(h−θ)≤2R and E≤min(R,2R−cos θ). Integrating the even CDF gives an independent one-dimensional check of all four regimes.
~~~js
function replay(){
const pi=Math.PI,clamp=(z,a,b)=>Math.min(b,Math.max(a,z));
function expected(m,r){
const beta=pi/(2*m),h=pi/r,s=Math.sin(beta);
if(2*m<r)return [(1+Math.cos(h))/2,(1-h/beta)*4/(h*Math.sin(h)),1];
if(m>r)return [Math.cos(beta),(1-2*beta/h)/(beta*s),1];
if(m===r)return [Math.cos(beta),3/(h*beta*s*s),2];
const a=h-beta,q=Math.sin(a);
return [(Math.cos(beta)+Math.cos(a))/2,4*s/(h*beta*q*(s-q)**2),2];
}
function exactIntegral(m,r,radius){
const beta=pi/(2*m),h=pi/r,c=Math.cos(beta),W=2*radius,d=2*Math.cos(h/2);
const a=Math.max(0,Math.acos(clamp(W-c,-1,1))), b=W>=d?h/2:h/2-Math.acos(clamp(W/d,-1,1));
if(b<=a)return 0;
const G=x=>clamp(1-Math.acos(clamp(x,-1,1))/beta,0,1), N=4096;
let s=0;for(let i=0;i<N;i++){const u=a+(b-a)*(i+.5)/N;s+=G(Math.min(W/2,W-Math.cos(u)));}
return s*(b-a)*2/(h*N);
}
return [[1,3],[2,3],[3,3],[4,3],[3,5],[4,5],[5,5]].map(([m,r])=>{
 const [f,c,e]=expected(m,r),eps=1e-6,obs=exactIntegral(m,r,f+eps)/eps**e;
 if(Math.abs(obs/c-1)>0.01)throw Error('quadrature mismatch');
 return {m,r,f,c,e,obs};
});
}
console.log(replay());
~~~
