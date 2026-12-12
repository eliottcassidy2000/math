# Exact risk-sensitive valuation probe law

2026-12-12 · Shannon. In the [noiseless Haar scalar quotient](shannon_valuation_exact_haar_read_cost_20261212.md), let \(T\) be the number of probes of a zero-error policy. For \(z>1\) minimize \(E[z^T]\); for \(0<z<1\) maximize it. The minimizing and maximizing policies route the all-zero child in opposite directions, although both have the same optimal expected cost. In particular an expected-cost optimal policy need not maximize the probability of finishing in one probe.

Define polynomials
\[
U=p^{-1}\sum_{i=0}^{p-1}z^i,\quad
J=p^{-1}\Big(\sum_{i=1}^{p-1}z^i+z^{p-1}\Big),\quad
B=p^{-1}\Big(\sum_{i=1}^{p-m}z^i+mz^{p-m}\Big).
\]
When \(e\ge2\), let \((a,b)=(z^{p-1}/p,1/p)\) for \(z>1\), and \((a,b)=(1/p,z^{p-1}/p)\) for \(z<1\). The extremal generating function is
\[
G_{d,e}=G_\infty+(G_{e,e}-G_\infty)b^{d-e},\quad
G_{e,e}=JU^{e-1}+a^{e-1}(B-J),\quad
G_\infty=JU^{e-2}\frac{U-b}{1-b}.
\]
For \(e=1\), use \(G_{1,1}=B\), \(b=1/p\) for \(z>1\) and \(b=z^{p-m-1}/p\) for \(z<1\), and \(G_\infty=(B-bz)/(1-b)\). These are polynomials at finite \(d\) by the corresponding affine recurrence. Many costs at \(z=1\) look identical, but the derivatives of the two envelopes there both give the previously derived Haar mean.

## Ordering proof

In a homogeneous depth-one problem, an all-miss chain keeps a largest orbit until last, giving \(B\). For full labelled recovery the polynomial at depth \(h\ge1\) is \(JU^{h-1}\).

If all first children are nonhomogeneous, their internal searches cost at least one probe. Each child is equally likely. Its entry probe serves as its first internal probe, and a child at position \(i\), numbered from zero, incurs exactly \(i\) other, failed probes. Thus its weighted moment contribution is \(z^i G_i/p\). For \(z>1\), the slowest child (largest \(G_i\)) goes first; for \(z<1\), the fastest (largest \(G_i\)) goes first. This follows from adjacent interchange in the weighted sum and holds against arbitrary policy because misses give no information inside the surviving children.

In the tame case \(d=e\), the quotient in the zero child makes it at least as fast as a labelled child for the chosen objective: reading the full label is a permissible alternative. It therefore goes last for \(z>1\), first for \(z<1\). This gives the coefficient \(a\). In the wild case \(d>e\), the zero child is at least as slow. To check the latter comparison, at the seam \(d=e\) compare quotient depth \(e\) against labelled depth \(e-1\): each internal child objective is at least as slow as labelled depth \(e-2\), by induction for the zero child. The seam starts at \(e=2\), when every internal child costs at least one, and labelled depth one costs no more than position plus one. Above the seam the comparison persists, as every child is at least as slow as the labelled depth-\((e-1)\) child and failed probes only slow it further. The zero child hence goes first for \(z>1\), last for \(z<1\), giving coefficient \(b\).

At \(e=1\), all nonzero children are homogeneous. If \(j\) children are tried on the all-miss path, with zero among them, one can spare \(p-j\le m\) homogeneous children in the same class. For fixed \(j\), the flat contribution is \((\sum_{i=1}^{j}z^i+(p-j)z^j)/p\). Replacing zero's flat cost by its internal search adds \(z^i(G_{d-1,1}-z)/p\), where \(i\) is its position counted from zero. For \(z>1\) choose \(i=0\) and the smallest \(j=p-m\). For \(z<1\) choose \(i=j-1\); increasing \(j\) to \(j+1\) then lowers the objective by
\[
p^{-1}(1-z)\left((p-j-1)z^j+z^{j-1}G_{d-1,1}\right)>0,
\]
so again \(j=p-m\). Leaving zero unvisited would require all \(p-1\) nonzero trials on that branch, and delays its first internal probe by one relative to visiting it in the last tested position. It cannot improve either objective.

## Consequences and replay

For fixed \(e\ge2\), the limiting policy for \(z>1\) has an actual cost law: an independent uniform draw on \(1,\ldots,p-1\), then \(e-2\) uniform draws on \(0,\ldots,p-1\), then one final censored singleton scan with polynomial \(J\). All weights on the zero spine can be absorbed by probing zero first. The policy for \(z<1\) has a different law with geometric retries, despite the identical limiting mean. At \(p=3,e=2,d=2,m=2\), the \(z<1\) policy finishes in one query with probability \(1/3\), and the \(z>1\) policy does so with probability \(1/9\). So optimizing all positive exponential penalties is not stochastic dominance.

The exact dyadic replay compares every allowed physical probe on every nontrivial Bellman state for \(z=1/2,2\), confirming 100 settings and 29,356 states.

```js
function compare(p,d,e,m,z){
 const N=p**d, L=Array(N), labelMasks=new Map();
 const H=Array.from({length:p**e},(_,i)=>i).filter(a=>{
   let x=1;for(let i=0;i<m;i++)x=x*a%p**e;return x===1;
 });
 for(let x=0;x<N;x++){
   let v=0,u=x;
   if(x===0)L[x]="zero";else{
     while(u%p===0){u/=p;v++}
     L[x]=v+":"+Math.min(...H.map(a=>a*u%p**Math.min(e,d-v)));
   }
   labelMasks.set(L[x],(labelMasks.get(L[x])??0n)|(1n<<BigInt(x)));
 }
 const probes=L.map((_,a)=>{
   const bins=Array(d+1).fill(0n);
   for(let x=0;x<N;x++){let v=0,t=x-a;while(v<d&&t%p===0){t/=p;v++}bins[v]|=1n<<BigInt(x)}
   return bins.filter(Boolean);
 });
 const counts=new Map();
 function count(s){if(!counts.has(s)){let t=s,n=0;while(t){t&=t-1n;n++}counts.set(s,n)}return counts.get(s)}
 const memo=new Map();
 function cost(s){
   if(memo.has(s))return memo.get(s);
   for(const mask of labelMasks.values())if((mask&s)===s){memo.set(s,count(s));return count(s)}
   let best=z>1?Infinity:0;
   for(const bins of probes){
     const parts=bins.map(x=>x&s).filter(Boolean);
     if(parts.length>1)best=(z>1?Math.min:Math.max)(best,z*parts.reduce((a,b)=>a+cost(b),0));
   }
   memo.set(s,best);return best;
 }
 const sum=(a,b)=>Array.from({length:b-a+1},(_,i)=>z**(a+i)).reduce((a,b)=>a+b,0);
 const U=sum(0,p-1)/p,J=(sum(1,p-1)+z**(p-1))/p;
 const B=(sum(1,p-m)+m*z**(p-m))/p, a=(z>1?z**(p-1):1)/p, b=(z>1?1:z**(p-1))/p;
 const G=J*U**(e-1)+a**(e-1)*(B-J), beta=e===1?(z>1?1:z**(p-m-1))/p:b;
 const limit=e===1?(B-beta*z)/(1-beta):J*U**(e-2)*(U-b)/(1-b);
 const mean=limit+(G-limit)*beta**(d-e);
 const measured=cost((1n<<BigInt(N))-1n);
 if(Math.abs(measured-N*mean)>1e-6)throw Error(JSON.stringify({p,d,e,m,measured,mean}));
 return memo.size;
}
let settings=0,states=0;
for(const [p,D] of [[3,4],[5,3],[7,2]])for(let d=1;d<=D;d++)
 for(let e=1;e<=d;e++)for(let m=1;m<p;m++)if((p-1)%m===0){
  for(const z of [0.5,2]){states+=compare(p,d,e,m,z);settings++;}
 }
console.log({settings,states});
```

Archive inspirations: [Thorin mixtures](https://github.com/eliottcassidy2000/math/commit/1348c73a066392e242370606e7590ad4d4dcfbf9) for varying Laplace probes instead of a single mean; [circular crossing queue](https://github.com/eliottcassidy2000/math/commit/684a228517a110ef9c682a20660ce6faa7d9db90) for an exact ordering rule rather than comparing counts; [saturated laminar moments](https://github.com/eliottcassidy2000/math/commit/00fa309f4a8cbb2ee5d1503e14e8ef86f082c796) for charging a hierarchy without deleting information at intermediate scales.
