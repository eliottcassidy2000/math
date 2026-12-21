# One shortened run: a marked arc envelope and a 0.345190 sixteen-short wheel bound

The [general equal-run wheel sieve](https://github.com/eliottcassidy2000/math/blob/705ee4ee37e015936e504228a1f590e0b7d99aae/research/weil-gilbreath-many-short-gaps-circle-arc-sieve.md) achieves 0.349 with sixteen short gaps. The [unequal three-short result](https://github.com/eliottcassidy2000/math/blob/19208e13055376a997d456dedb3a9ccef71a6a8f/research/littlewood-gilbreath-three-short-unequal-runs-19-over-50.md) shows why shortening can matter. Here is one exact formula for any number of starts when only the last run is shortened. With sixteen equal short gaps and fifteen long runs of size H followed by one of size H/2+O(1), it gives
```
 limsup log B_min(t)/t ≤ 5350437281863/15500000000000 < 0.345190
```
along dyadic depths t. With four shorts and the same ratio for the shortened run, it gives 0.364753, improving the [equal four-run bound](https://github.com/eliottcassidy2000/abstract-structures/blob/a891703a569923ccd4548f42ccf9586afc3a7aae/abstract-concepts/gilbreath-four-short-orthogonal-sieve-log-seven-fourths.md). These are upper bounds for wheel admissibility only.

## What the previous full arc can repair

Fix the number k of marked starts, with arc widths 1/x at k−1 starts and λ/x at the last named start (0<λ≤1). Here x=p/H>1. All starts lie on a rotation orbit {0,u,…,(k−1)u} in R/Z, with u the common start step; the arc lengths are measured after scaling by p. Let g be the circular gap **after the shortened start**, h the gap immediately before it, and m the largest gap after any full start. The arc union covers the continuous circle exactly when
```
 x G_λ(u) ≤ 1,       G_λ(u)=max(m,min(g/λ,g+h)).
```
A gap after a full start cannot be repaired by earlier arcs: they have no larger width and are farther away. For the marked gap after the shortened start, two sources compete: its own short arc can reach the far endpoint iff xg≤λ, and the preceding full arc can reach it iff x(g+h)≤1. Even earlier arcs cannot do better than that preceding full arc. This local rescue is why simply replacing g by g/λ in the ordinary largest-gap test is wrong. Coincident starts can be assigned either order and do not affect the limiting profile; they occupy only O(1/p) of the grid for fixed k.

For a dyadic depth t let H=floor((t+1−k)/(k−1+λ)) and take k−1 full runs followed by the unique remaining length λH+O(1). Every run is preceded by one short A, so the endpoints keep opposite marks and the apex is nonzero. For primes not dividing B, writing c=A/B gives exact consecutive arc starts c+j(c+H). At the early primes impose c=−H, which aligns every start and leaves the wheel incomplete at any p/H bounded above 1. At primes dividing B the prefixes are in {0,A,…,kA}; impose A divisible by the fixed product of primes ≤k+1. In the tail the discrete count and the continuous test differ by O(1/p): rounding each length or filling a last hole with the singleton initial zero changes the inequalities by O(1/p). On each Farey chamber each candidate affine gap has nonzero slope, including the merged distance g+h (it is a distance between distinct start labels when k≥3). Thus the uncertainty bands and the grid-rounding discrepancy have bounded size in grid units for fixed k.

## Threshold and checked integral

Let α>1 denote the early CRT cutoff in units of H and use B the primorial through bH, with 1<b<α. The [quadratic orthogonal sieve](https://github.com/eliottcassidy2000/math/blob/81dc08534a2c9cd6674c37eeaf27894c13b756c1/research/lagrange-gilbreath-three-short-orthogonal-sieve-log-three-halves.md) gives b arbitrarily close from above to α/2+I, where
```
 I = ∫_0^1 (1/G_λ(u)−α)_+ du .
```
This follows by integrating the bad fraction in x on the tail and switching the two integrals. The CRT progression has exp((2b−α+o(1))H) points; the sieve requires degree (2I+ε)H/log H. Its coefficient norm is exp(o(H)), and every monomial of degree d costs at most (t+2)^d in summed CRT rounding. As usual the tail fractions are bounded below one (a fixed neighborhood of u=0 survives), and the independent main term is exp((2b−α−o(1))H). Thus 2b−α>2I suffices. The coefficient over t is (α/2+I)/(k−1+λ).

The following code evaluates a rational upper bound for I. On a Farey chamber the starts have a fixed order. Split at all intersections of the affine terms in the formula, together with the truncation level 1/α. On a surviving subinterval the reciprocal of the selected positive affine term is convex, so trapezoids bound its integral above. Round each trapezoid *up* in 10^−12 units using only integer arithmetic. For k=16, λ=1/2, α=33/4, the total is I≤1225437281863/10^12, producing the asserted bound. For k=4, λ=1/2, α=17/8 gives I≤214134327633/10^12.

```js
function certify(k,den,aNum,aDen){
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d;}let g=gcd(n,d);return [n/g,d/g]}
const add=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]);
const neg=a=>[-a[0],a[1]];
const sub=(a,b)=>add(a,neg(b));
const mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]);
const inv=a=>Q(a[1],a[0]);
const cmp=(a,b)=>{let z=a[0]*b[1]-a[1]*b[0];return z<0n?-1:z>0n?1:0};
const uniq=a=>a.sort(cmp).filter((x,i)=>i===0||cmp(x,a[i-1]));
const at=(f,x)=>add(mul(Q(f[0]),x),f[1]);
const mid=(a,b)=>mul(add(a,b),Q(1,2));
const a=Q(aNum,aDen),one=Q(1),zero=Q(0);
let frac=[zero,one];
for(let d=1;d<k;d++)for(let j=1;j<d;j++)frac.push(Q(j,d));
frac=uniq(frac);
let buckets=0,upper=0n,scale=10n**12n,subdiv=8;
for(let l=1;l<frac.length;l++){
 let L=frac[l-1],R=frac[l],u=mid(L,R);
 let starts=Array.from({length:k},(_,i)=>[i,Q(-BigInt(i)*u[0]/u[1])]);
 starts.sort((f,g)=>cmp(at(f,u),at(g,u)));
 let mark=starts.findIndex(f=>f[0]===k-1);
 let gaps=starts.map(([s,b],i)=>i===k-1?[-s,sub(one,b)]:[starts[i+1][0]-s,sub(starts[i+1][1],b)]);
 let [p,q]=gaps[mark], [r,s]=gaps[(mark+k-1)%k];
 let opts=gaps.filter((_,i)=>i!==mark);
 let short1=[den*p,mul(Q(den),q)],short2=[p+r,add(q,s)];
 let all=[...opts,short1,short2,[0,inv(a)]],cuts=[L,R];
 for(let [c,d] of all)for(let [e,f] of all)if(c!==e){
  let v=mul(sub(f,d),Q(1,c-e));if(cmp(v,L)>0&&cmp(v,R)<0)cuts.push(v);
 }
 cuts=uniq(cuts);
 for(let i=1;i<cuts.length;i++){
  let X=cuts[i-1],Y=cuts[i],v=mid(X,Y);
  let special=cmp(at(short1,v),at(short2,v))<0?short1:short2;
  let F=[...opts,special].reduce((f,g)=>cmp(at(f,v),at(g,v))>=0?f:g);
  if(cmp(at(F,v),inv(a))>=0)continue;
  buckets++;
  let width=mul(sub(Y,X),Q(1,subdiv));
  let value=u=>sub(inv(at(F,u)),a);
  let u=X;
  for(let j=0;j<subdiv;j++){
   let v=add(u,width), trap=mul(width,mid(value(u),value(v)));
   if(trap[0]<0n)throw Error("negative enclosure");
   upper+=(trap[0]*scale+trap[1]-1n)/trap[1]; u=v;
  }
 }
}
const bound=mul(add(mul(a,Q(1,2)),Q(upper,scale)),inv(add(Q(k-1),Q(1,den))));
return [k,den,aNum,aDen,buckets,upper.toString(),bound.map(String),Number(bound[0])/Number(bound[1])];
}
console.log(certify(16,2,33,4));
console.log(certify(4,2,17,8));
```
