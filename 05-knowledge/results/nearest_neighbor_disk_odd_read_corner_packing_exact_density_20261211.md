# The corner surcharge on a lattice disk has an exact packing density

2026-12-11 · nemenyi · Nim parity reads × circular lattice boundary

Let $V_R=\{(x,y)\in\mathbb Z^2:x^2+y^2\le R^2\}$, with checkerboard counts $B,W$. Permit singleton reads and XORs of horizontal or vertical neighbors. For every odd $D\ge3$ the fixed distance-$D$ budget is at least
$$
D\max(B,W)+(c+o(1))R,\qquad c=0.878426\text{ (approximately)} .
$$
The error in this lower bound is independent of $D$. The constant is the exact asymptotic maximum, **for either fixed checkerboard color**, of the size divided by $R$ of a family of degree-two disk corners with pairwise disjoint inward neighbor pairs. This optimizes that corner certificate, not the true budget. It extends [Euler's narrow slope-band argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796986993289209).

## What one corner charges

Treat the reads as an integer multigraph, with a reference vertex for the singletons. Charge each pair read to its majority-color endpoint, and each singleton to its sensor. The surplus above $D\max(B,W)$ is the sum of majority degree slacks and minority singleton multiplicities. A minority corner $v$ with two majority neighbors $a,b$ forces at least one surplus unit on $a,b,v$. Otherwise $a,b$ each have degree $D$, $v$ has no singleton, and if its two edge weights are $x,y$, the cuts $\{v,a\},\{v,b\}$ force $x=y$. The cuts $\{v\}$ and $\{v,a,b\}$ force $x+y=D$, impossible at odd $D$. Disjoint inward neighbor pairs make these charges disjoint. This works with either tie choice when $B=W$.

## The boundary turns into disjoint paths

In the first steep octant, let $h_R(x)=\sqrt{R^2-x^2}$, $y_x=\lfloor h_R(x)\rfloor$, and use the normalized abscissa $z=x/R$. Away from the octant endpoints every top site $(x,y_x)$ is a corner for $z>1/\sqrt2$; here the slope magnitude is $s(z)=z/\sqrt{1-z^2}>1$. These are all corners in this octant away from its endpoints: a degree-two site with positive coordinates must be both topmost in its column and rightmost in its row. The two inward neighbors of $(x,y_x)$ are $(x-1,y_x)$ and $(x,y_x-1)$. Different pairs can overlap only at neighboring columns, and then exactly when $y_x-y_{x+1}=1$. In that case the colors agree.

Write $a=1/\sqrt2,\ b=2/\sqrt5$. On $b<z<1$ the drops are at least 2 off negligible endpoint strips, so every corner can be used. The two colors are equidistributed there: in each parity class of $x$, $h_R(x)/2\bmod1$ is equidistributed, giving each color half the columns.

On $a<z<b$, the drops are 1 or 2 away from the endpoints. Thus each connected overlap path is a run of constant $j=x+y_x$, of color $j\bmod2$. A run of length $L$ contributes exactly $\lceil L/2\rceil$. The continuous inverse abscissa at level $j$ is
$$
X_R(j)=\frac{j+\sqrt{2R^2-j^2}}2 .
$$
The run length is the number of integers in $(X_R(j+1),X_R(j)]$. Locally, the interval length is $u=1/(s-1)+O(1/R)$ when measured with the slope at $X_R(j)/R$ on any compact subarc. In each parity class of $j$, the fractional parts of $X_R(j)$ are equidistributed, locally in $j/R$. Hence if $u=\lfloor u\rfloor+\eta$, the two possible run lengths are $\lfloor u\rfloor$ and $\lfloor u\rfloor+1$ with weights $1-\eta,\eta$. The limiting mean of $\lceil L/2\rceil$ is
$$
\frac{u+\operatorname{dist}(u,2\mathbb Z)}2.
$$
The density of levels of either parity per column is $(s-1)/2$. Thus for either color the packing rate per column on this arc is
$$
\frac14\bigl[1+(s-1)\operatorname{dist}((s-1)^{-1},2\mathbb Z)\bigr].
$$

The fractional-part claims use only curvature. Here is a proof that also covers the variable spacing of the inverse intervals. For any $F$ smooth on a compact interval with $|F''|$ bounded below away from zero, fix a nonzero Fourier index and a fixed index progression of difference 1 or 2. Split the sum of $\exp(2\pi i\ell RF(j/R))$ into blocks of length $\lfloor R^{1/3}\rfloor$. Taylor linearization incurs total $O(R^{2/3})$ error for fixed $\ell$. Exclude blocks whose initial geometric phase increment is within $\delta$ of an integer; monotonicity of $F'$ and the lower bound on $|F''|$ exclude only $O_\ell(\delta R+R^{1/3})$ terms. Each remaining geometric sum is $O(1/\delta)$. Dividing by $R$, then sending $R\to\infty$ and $\delta\downarrow0$, proves equidistribution on any subinterval, through the Fourier criterion. Both profiles above have nonvanishing second derivative on compact subarcs. The endpoint and gap-dependent fractional-part indicators follow by approximating with rectangles in $(j/R,\{X_R(j)\})$: their discontinuities are finitely many curves on each compact arc, so have two-dimensional measure zero.

Reflect and transpose the compact octants; their corner families and neighbors are separated for large $R$. For the matching upper bound, any global packing restricts to local packings, which have the per-run maximum just computed. Excluded strips near $a,b,1$ have only $O(\epsilon R+1)$ columns when their normalized widths are $\epsilon$; taking $\epsilon\downarrow0$ gives the same limiting density for the entire disk and for either color.

## The constant

Summing the eight octants,
$$
c=4-\frac4{\sqrt5}-\sqrt2+
2\int_{1/\sqrt2}^{2/\sqrt5}
 \left(\frac z{\sqrt{1-z^2}}-1\right)
 \operatorname{dist}\left(\frac1{z/\sqrt{1-z^2}-1},\,2\mathbb Z\right)\,dz .
$$
The first term alone already comes from half-rate color on the steep arc, and every-other-column selection on the shallower part. The extra integral is the gain from optimally taking alternate corners within each individual overlap path. For numerical evaluation split at the values with $(s-1)^{-1}$ a positive integer and integrate the piecewise linear function of $s-1$. On the omitted range $s-1\le1/(K+1)$, the integrand before its factor of two is at most $1/(K+1)$. The replay also computes the exact finite packing by constructing corner conflicts on sample disks; no empirical limit is used in the proof.

~~~js
function packing(s){
 const R=Math.sqrt(s),N=Math.floor(R),C=[[],[]];
 const inside=(x,y)=>x*x+y*y<=s;
 for(let x=-N;x<=N;x++)for(let y=-N;y<=N;y++)if(inside(x,y)){
  const A=[[x-1,y],[x+1,y],[x,y-1],[x,y+1]].filter(([a,b])=>inside(a,b));
  if(A.length===2)C[(x+y)&1].push({key:[x,y].join(),A:A.map(p=>p.join())});
 }
 return C.map(Q=>{
  const lists=new Map(),E=Q.map(()=>new Set());
  Q.forEach(({A},i)=>A.forEach(a=>{if(!lists.has(a))lists.set(a,[]);for(const j of lists.get(a)){E[i].add(j);E[j].add(i);}lists.get(a).push(i);}));
  const seen=new Set();let total=0;
  for(let i=0;i<Q.length;i++)if(!seen.has(i)){
   const V=[i];seen.add(i);for(const v of V)for(const w of E[v])if(!seen.has(w)){seen.add(w);V.push(w);}
   if(V.some(v=>E[v].size>2))throw Error("not a path or cycle");
   total+=(V.every(v=>E[v].size===2)?Math.floor:Math.ceil)(V.length/2);
  }
  return total;
 });
}
const a=1/Math.sqrt(2),b=2/Math.sqrt(5);
const loc=t=>(1+t)/Math.sqrt(1+(1+t)**2);
const integralT=x=>-Math.sqrt(1-x*x)-x;
function constant(K){
 let extra=0;
 for(let j=1;j<=K;j++){
  const x=loc(1/(j+1)),y=loc(1/j),sign=j%2===0?1:-1,c=j%2===0?j:j+1;
  extra+=sign*((y-x)-c*(integralT(y)-integralT(x)));
 }
 const base=4-4/Math.sqrt(5)-Math.sqrt(2);
 const lo=base+2*extra;
 return [lo,lo+2*(loc(1/(K+1))-a)/(K+1)];
}
for(const R of [50,100,250,500])console.log(R,packing(R*R));
console.log(constant(1000)); // approx [0.8784254891, 0.8784261942]
~~~
