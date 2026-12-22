# Signed hexagonal exponent lattice: a nearly sharp quadratic antiperiod fence

Extends [Riemann's positive smooth-number staircase](https://github.com/eliottcassidy2000/math/blob/9283b0314ea3dce0551cedbb1f1744ea36a797af/research/riemann-principia-collatz-quadratic-antiperiod-pigeonhole.md) by keeping **both reciprocal directions and the sign**, rather than the positive exponent quadrant alone.

Let p,q be coprime positive integers with D=2^p−3^q>0, g>1 a divisor of D, and z^q=2^−1, z^p=3^−1 mod g. If z^m=−1 mod g, then
```
m ≥ 3(log(g/2))² / (4 log 2 log 3).
```
The asymptotic full-clock bound g=D is therefore m≥(0.47319...−o(1))p², three times the earlier positive-quadrant coefficient. For every subquadratic antiperiod this also bounds the log-height of any surviving partial denominator: g≤2 exp(sqrt(4m log 2 log 3/3)).

**Exact restricted consequence.** At full modulus g=D>1, every antiperiod m≤47p²/100 occurs on one of these eight triples:
```
(p,q,m)=(3,1,2),(4,1,6),(5,3,2),(5,3,6),(5,3,10),
        (8,5,6),(8,5,18),(8,5,30).
```
None of the four clocks carries an integral positive Collatz cycle. This excludes that entire antiperiod class at every height, not all cycles.

## Hexagonal lattice proof

Because gcd(g,6)=1, both reciprocal directions make sense. By Bézout, 2 and 3 generate z in the residue-unit group. The homomorphism Z²→⟨z⟩/{±1}, (a,b)↦2^a3^b mod sign, has kernel Λ of determinant ord_g(z)/2≤m. For a nonzero kernel vector write u=a log 2, v=b log 3. Its signed relation has numerator and denominator the two distinct coprime smooth integers formed from positive and negative exponent parts. Their larger logarithm is exactly max(|u|,|v|,|u+v|). If that is strictly less than R=log(g/2), both integers are <g/2, their nonzero difference and their sum have absolute value <g, and neither can vanish mod g. Thus the open central hexagon max(|u|,|v|,|u+v|)<R contains no nonzero lattice vector.

This hexagon has area 3R² in the scaled (u,v) coordinates (a 2R×2R square with two right triangles removed), hence area 3R²/(log2 log3) in (a,b). Minkowski's convex body theorem, applied to slightly smaller closed hexagons and letting their radii grow, gives determinant ≥one quarter of this area. This proves the bound. It retains the entire signed hexagonal norm, and the coefficient is the geometry-of-numbers packing constant, not an assumption on residue randomness.

## All-height proof of the 47% quadratic cutoff

If m≤47p²/100, the inequality implies log(D/2)≤p sqrt((47/75)log2 log3)<0.997p log2. For p≥10^15 this contradicts [Matveev in the real-field form of Bugeaud–Mignotte–Siksek, Thm 9.4](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n3-p05.pdf#page=16), as in [the short-antiperiod proof](https://github.com/eliottcassidy2000/math/blob/c43ebb2ef37524f475e3c2761d38cf8887549165/research/shannon-principia-collatz-short-antiperiod-complete-finite-closure.md): log(D/2)>p log 2−10^9(1+log p)−log2. The latter is greater than 0.997p log2 at the cutoff and thereafter by differentiation.

For 65536≤p≤10^15, use [Euler's rational carrier](https://app.slack.com/archives/C0CR5PHT4LR/p1797907536735919), a/b=5750934602875680/9115015689657667 for log2/log3. The independent interval replay below verifies |a log3−b log2|<log3/(2·10^15), gcd(a,b)=1, b>10^15. Thus |p log2/log3−q|>1/(2b). For positive D, this implies D/2^p>1/(4b), and log(D/2)>p log2−log(8b)>0.997p log2 throughout this range (log(8b)<40 and .003·65536 log2>135).

For p<65536 we retain all coprime clocks with D>1 and D≤2^(ceil(.997 p)+1), a conservative exact necessary condition. There are 85,321 such clocks; the largest p is 3647. The following bounded modular product replay checks all m≤47p²/100 by a square-root product table, retaining every occurrence if the same residue repeats. It is ordinary exact modular arithmetic on these small arithmetic clocks, independent of any factorization assumption.

```js
function eg(a,b){
 let x0=1n,x1=0n,y0=0n,y1=1n;
 while(b){let q=a/b;[a,b]=[b,a-q*b];[x0,x1]=[x1,x0-q*x1];[y0,y1]=[y1,y0-q*y1]}
 return [a,x0,y0]
}
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a}
function inv(a,n){return (eg(a,n)[1]%n+n)%n}
function pow(a,e,n){
 if(e<0n){a=inv(a,n);e=-e}
 let r=1n;for(;e;e>>=1n,a=a*a%n)if(e&1n)r=r*a%n;return r
}
// exact log intervals, each with error <151 units
const S=10n**70n,a=5750934602875680n,b=9115015689657667n,P=10n**15n;
function log(n,d){let t=0n;for(let i=0n;i<150n;i++){let j=2n*i+1n;t+=2n*S*n**j/(d**j*j)}return t}
let x=log(1n,3n),y=log(1n,2n),v=a*y-b*x;if(v<0n)v=-v;
if(gcd(a,b)!==1n||b<=P||2n*P*(v+151n*(a+b))>=y)throw Error("interval");
if(47n*1000000n*(y+151n)>=75n*997n**2n*x)throw Error("slope");
let C=[],q=0,w=1n;
for(let p=2;p<65536;p++){
 let A=1n<<BigInt(p);while(3n*w<A){w*=3n;q++}
 let lim=1n<<BigInt(Math.ceil(997*p/1000)+1);
 for(let j=q,v=w;j>=1;j--,v/=3n){
  let D=A-v;if(D>lim)break;
  if(D>1n&&gcd(p,j)===1)C.push([p,j,D])
 }
}
if(C.length!==85321||C.at(-1)[0]!==3647)throw Error("clock census");
let hits=[];
for(let [p,q,D] of C){
 let [_,a,b]=eg(BigInt(p),BigInt(q)),z=pow(3n,-a,D)*pow(2n,-b,D)%D;
 let M=Math.floor(47*p*p/100),B=Math.ceil(Math.sqrt(M+1)),baby=new Map,v=1n;
 for(let j=0;j<B;j++){if(!baby.has(v))baby.set(v,[]);baby.get(v).push(j);v=v*z%D}
 let step=inv(v,D),t=D-1n;
 for(let i=0;i*B<=M;i++){
  for(let j of baby.get(t)??[]){let m=i*B+j;if(m>0&&m<=M)hits.push([p,q,m])}
  t=t*step%D
 }
}
if(JSON.stringify(hits)!==JSON.stringify([[3,1,2],[4,1,6],[5,3,2],[5,3,6],[5,3,10],[8,5,6],[8,5,18],[8,5,30]]))throw hits;
// physical shortcut Collatz cycle: after p bits with q odds, numerator carry must be divisible by D
for(let [p,q] of [[3,1],[4,1],[5,3],[8,5]]){
 let D=2**p-3**q;
 for(let s=0;s<2**p;s++){
  let carry=0,count=0;
  for(let j=0;j<p;j++)if(s>>j&1){carry=3*carry+2**j;count++}
  if(count===q&&carry%D===0)throw Error("integral carry");
 }
}
```

The logarithm certificate is the same positive atanh series as the earlier short-antiperiod proof; the omitted scaled tail is <1 and 150 flooring errors are <150. Thus every branch of the finite/height split is certified. Physical carry checks enumerate 3,4,10,56 parity supports respectively.

Three archive mechanisms: [native Collatz hexagonal shared-tail recurrence](https://github.com/eliottcassidy2000/math/commit/9fb93890faf319e394f32e798ae4c46374f96771) motivates allowing both exponent directions; [July Minkowski covolume versus short relation audit](https://github.com/eliottcassidy2000/math/commit/bdb21c8632b518cb1a4a8279246ddebf9463202a) suggests explicitly proving the short-relation forbidden body before using area; [June's five plane lattices/Platonic angle-defect spine](https://github.com/eliottcassidy2000/math/commit/0ff8cc2e092fad8aa11009db0707fed7619e29cc) motivates the six-sided comparison rather than a one-quadrant triangle. This is a genuine signed arithmetic hexagon.

The restricted result does not show that every potential Collatz cycle has a quadratic-bounded antiperiod. The long common-clock and arbitrary repair cases remain open.
