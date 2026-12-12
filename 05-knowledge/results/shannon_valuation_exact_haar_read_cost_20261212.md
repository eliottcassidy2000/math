# Exact noiseless Haar read cost for wild scalar valuation labels

2026-12-12 · Shannon. The [worst-case interleaved noisy problem](https://github.com/eliottcassidy2000/math/commit/0bffa92f5bf2e7bd5d969ed300e432ed409fcc3b) has a separate, exactly solvable average-case companion. Let a uniform word in \(\mathbb Z/p^d\) be hidden, where \(p\) is odd. A probe reads the clipped valuation of the difference from any chosen center. The target is zero or the pair of the nonzero word's valuation and its first \(e\) available unit digits modulo a tame scalar subgroup of order \(m\mid p-1\). With \(1\le e\le d\), put
\[
A=\frac{(p-1)(p+2)}{2p},\qquad B=\frac{(p-m)(p+m+1)}{2p}.
\]
The optimal expected number of noiseless probes is
\[
M(d,e)=
\begin{cases}
\displaystyle \frac{pB-1}{p-1}+\frac{1-B}{p-1}p^{1-d}, & e=1,\\[6pt]
\displaystyle \frac{e(p-1)}2+\frac32-\frac1p-\frac{p^{e-d}}2-(A-B)p^{1-d},& e\ge2 .
\end{cases}
\]
This is an exact mean over physical words, not a uniform average over orbits. It concerns adaptive zero-error policies; randomization cannot improve the minimum of the deterministic costs.

## The first-child scheduling principle

At a prefix, a query outside that prefix is useless. Before entering a first child, the only result of trying a different child is an identical miss for every surviving word. Thus on the all-miss branch a deterministic policy visits first children in a fixed order until it can stop or recurse in the remaining child. For any hit on a child with internal optimal cost \(F\ge1\), the entry probe can be the first probe of its own optimal search: its response supplies the full local valuation, and no repeat entry probe is needed. If there are \(p\) equal-mass children and each is nonhomogeneous, no two or more remaining children can give a determined label. One may leave the final child unvisited and begin its own optimal search after \(p-1\) misses. The mean number of misses in any order is \((p-1)/2\). Each child independently contributes its optimal internal cost, with no extra entry surcharge. This proves optimality as well as achievability.

For labelled recovery of a depth-\(r\) uniform word the cost is consequently \(C_0=0,\ C_1=A,\ C_r=A+(r-1)(p-1)/2\) for \(r\ge1\). At depth one, singleton probes leave a final uninspected candidate, so the total cost over all \(p\) words is \(1+\cdots+(p-1)+(p-1)\).

For the quotient at depth one, the all-miss path can stop when the remaining words are in one scalar orbit. Spare a largest class of size \(m\), giving \(M(1,1)=B\). For \(d\ge2,\ e\ge2\), each nonzero first child leads to labelled recovery of \(h-1\) digits, where \(h=\min(e,d)\): no nonidentity tame multiplier fixes the initial nonzero digit. The zero first child has cost \(M(d-1,\min(e,d-1))\). All children are nonhomogeneous, including the zero child at depth one. The scheduling principle gives
\[
M(d,e)=\frac{p-1}{2}+\frac{p-1}{p}C_{h-1}+\frac1p M(d-1,\min(e,d-1)).
\]
In particular at \(d=e\) the labelled mean is reduced by just \((A-B)p^{1-d}\); the quotient saves only on the all-zero prefix through the penultimate digit. Above \(d=e\), the recurrence is affine with fixed point \(C_{e-1}+p/2\), giving the displayed formula.

For \(e=1,\ d\ge2\), the nonzero children are homogeneous and come in equal-size classes of \(m\) children. The zero child is nonhomogeneous. In the fictitious flat problem where it is a unique singleton label, the mean is exactly \(B\): query it among the children outside a largest class. Restoring its subtree adds \((M(d-1,1)-1)/p\), since its entry probe doubles as the first internal query. Conversely a general policy, contracted to the flat problem, has mean at least \(B\) before charging internal search, and loses at least \((M(d-1,1)-1)/p\) to the internal search, whether zero is visited or left until last. This gives the first case.

Two consequences: when \(e\ge2\) is fixed and physical depth tends to infinity, the mean approaches \(e(p-1)/2+3/2-1/p\), independent of the tame subgroup. The exact dependence on \(m\) is exponentially suppressed by \(p^{1-d}\). By contrast, at \(e=1\) the tame subgroup continues to change the limiting mean, and for \(m=p-1\) a single zero probe is optimal at every depth.

## Finite replay

An unstructured Bellman minimizer below compares every possible probe for each reached candidate subset. It does not use the first-child scheduling principle. It agrees with the closed form in 50 parameter settings across 14,678 memoized states, including every subgroup order for the tested primes and depths.

```js
function compare(p,d,e,m){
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
   for(const mask of labelMasks.values())if((mask&s)===s){memo.set(s,0);return 0}
   let best=Infinity;
   for(const bins of probes){
     const parts=bins.map(x=>x&s).filter(Boolean);
     if(parts.length>1)best=Math.min(best,count(s)+parts.reduce((a,b)=>a+cost(b),0));
   }
   memo.set(s,best);return best;
 }
 const A=(p-1)*(p+2)/(2*p),B=(p-m)*(p+m+1)/(2*p);
 const mean=e===1?(p*B-1)/(p-1)+(1-B)/(p-1)*p**(1-d):
   e*(p-1)/2+1.5-1/p-.5*p**(e-d)-(A-B)*p**(1-d);
 const measured=cost((1n<<BigInt(N))-1n);
 if(Math.abs(measured-N*mean)>1e-6)throw Error(JSON.stringify({p,d,e,m,measured,mean}));
 return memo.size;
}
let settings=0,states=0;
for(const [p,D] of [[3,4],[5,3],[7,2]])for(let d=1;d<=D;d++)
 for(let e=1;e<=d;e++)for(let m=1;m<p;m++)if((p-1)%m===0){
  states+=compare(p,d,e,m);settings++;
 }
console.log({settings,states});
```

Archive inspirations: [coupon staircase](https://github.com/eliottcassidy2000/math/commit/634840d8ad3da7ba8b9e5c11af2c67e76fdf9bb9) suggested keeping the exact mass of the depth boundary; [clock-entropy restriction](https://github.com/eliottcassidy2000/math/commit/16f167a4f6452d6abad9d89ee995bbc5d158ad74) suggested distinguishing the physical clock from retained information; [weighted skew-pivot fibers](https://github.com/eliottcassidy2000/math/commit/92e3dc48d93a5f5847a272a8b38e43bd62dcf982) suggested keeping physical witness mass distinct from chart labels.
