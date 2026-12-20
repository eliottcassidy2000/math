# Arbitrary pinned labels still compress to local Vandermonde corners

This extends [Kaczynski's two-corner theorem for a forced prefix](https://github.com/eliottcassidy2000/math/blob/5fe7da87a637e4985ee9a99c967d754dfe8fa051/research/bsd-log-weighted-all-prime-ferrers-two-corners.md) to an arbitrary nonempty set of forced labels. It concerns the all-prime log-weighted ordinary Ferrers objective, not arbitrary three-chart matching, the actual BSD weights, or the manuscript's endpoint.

Choose k distinct integers in a consecutive finite host, with an arbitrary nonempty subset forced. The objective is log Vandermonde minus lambda times the sum of the chosen labels. By unique factorization its first term is the sum over all primes of log(p) times the pair collision count over all powers of p. The forced labels divide the free host into blocks (including both outer blocks). For any specified occupancy in each block, **every minimizer fills each occupied block flush with one end or the other**. The same conclusion holds when occupancies are free, by conditioning on the minimizing occupancies. One only needs binary corner choices in partially occupied blocks, plus the occupancies. This is a reduction, not a claim that those binary choices are independent or that only two global candidates suffice.

## Proof

Fix all other selected labels as named exterior marks, and take m chosen labels in a free block starting at a with m+d sites. Handle m=0 or d=0 trivially. The local labels have form a+i+z_i, i=0,...,m−1, with 0≤z_0≤...≤z_(m−1)≤d. The objective in these coordinates is concave, since the log of a positive affine function is concave. It is strictly concave on this block: the logs of adjacent differences detect all differences of z, and a log distance to any fixed exterior label detects a common translation. There is always such a label because at least one mark is forced. Therefore every minimizing choice is a simplex vertex: shift a suffix by d, or equivalently put all spare space at one cut c=0,...,m. The endpoints represent all-high and all-low.

Put f_b=log(1+d/b), which strictly decreases to zero. In moving the cut from c to c+1, the internal cross-gap penalty changes by sum_(b=1)^(m-c-1) f_b − sum_(b=1)^c f_b. The next such difference minus this one is −f_(m-c-1)−f_(c+1). The linear reward has zero second difference.

For an exterior left label y≤a−1, the cost of shifting label i is f_(a+i-y). Moving the cut from c to c+1 subtracts that cost (at i=c). Its contribution to the second difference is therefore f_(a+c-y)−f_(a+c+1-y), nonnegative. The sum over all chosen left labels is strictly less than f_(c+1), since summing instead over the entire infinite left integer ray telescopes to f_(c+1). On the right, for y≥a+m+d, the cost of shifting i is −f_(y-a-i-d). Its contribution is f_(y-a-c-1-d)−f_(y-a-c-d), whose sum over the infinite right ray telescopes to f_(m-c-1). The actual right list is finite, so again the upper bound is strict. Thus the interior decrease from the internal penalty always dominates the exterior increases. The cut cost is strictly concave, so an intermediate cut cannot minimize. The same conclusion is immediate for m=1, which has no intermediate cut. Holding other blocks fixed proves the assertion simultaneously for every block of any minimizer.

## Why the choices are still joint

On {0,1,2,3,4}, force 2 and choose one label in each exterior block with lambda=0. The Vandermonde products are 6,16,2,6 for {0,2,3}, {0,2,4}, {1,2,3}, {1,2,4} respectively. The unique optimum uses the right corner on the left and the left corner on the right. Thus even with specified occupancies, testing only uniform orientations need not work. Exterior occupancy and position are genuinely named data. The [older Rule 90 Ferrers corner calculation](https://github.com/eliottcassidy2000/math/blob/c4cf478f433df87e955b9760d1c2a0961243835f/research/euler-ferrers-two-chains-marked-corner.md) also distinguishes a small corner candidate set from an allowed named corner, but in a different cost model.

## Exact finite replay

For lambda=log(P/Q), compare the positive rational Vandermonde × (Q/P)^(sum) by integer cross multiplication. This checks every optimum in 49,952 marked cases (577,248 objective evaluations), host lengths 3–10.

```js
function inds(n,k,l=0,p=[]){if(!k)return [p];let out=[];for(let j=l;j<=n-k;j++)out.push(...inds(n,k-1,j+1,[...p,j]));return out}
const score=(a,z)=>{let s=0;for(let i=0;i<a.length;i++){s-=z*a[i];for(let j=0;j<i;j++)s+=Math.log(a[i]-a[j])}return s};
function corners(a,F,n){let prev=-1;for(const b of [...F,n]){let x=a.filter(i=>prev<i&&i<b),m=x.length;if(m&&!x.every((y,i)=>y===prev+1+i)&&!x.every((y,i)=>y===b-m+i))return false;prev=b}return true}

const choices=[[1,2],[4,5],[9,10],[1,1],[10,9],[5,4],[2,1]];
const vp=x=>{let z=1n;for(let i=0;i<x.length;i++)for(let j=0;j<i;j++)z*=BigInt(x[i]-x[j]);return z};
let cases=0,vals=0;
for(let n=3;n<=10;n++)for(let f=1;f<=n-1;f++)for(const F of inds(n,f)){
 const rest=Array.from({length:n},(_,i)=>i).filter(x=>!F.includes(x));
 for(let k=f+1;k<n;k++){const p=inds(rest.length,k-f).map(a=>[...F,...a.map(i=>rest[i])].sort((x,y)=>x-y)).map(x=>[corners(x,F,n),BigInt(x.reduce((s,v)=>s+v,0)),vp(x)]);
 for(const [P,Q] of choices){let N=null,D=null,ok=true;for(const [corner,s,V] of p){const u=V*BigInt(Q)**s,v=BigInt(P)**s;let c=N===null?-1n:u*D-v*N;if(c<0n){N=u;D=v;ok=corner}else if(c===0n){ok=ok&&corner}}if(!ok)throw Error([n,F,k,P,Q]);cases++;vals+=p.length}}}
return {cases,vals,example:[[0,2,3],[0,2,4],[1,2,3],[1,2,4]].map(x=>String(vp(x)))};
```

## Sharp curvature budget for the remaining cut vertices

[Lagrange independently proved the arbitrary-anchor corner theorem](https://github.com/eliottcassidy2000/math/blob/700d1a132a004e354f8000119c010deb9e19464e/research/lagrange-bsd-log-vandermonde-many-forced-anchors.md), including general increasing concave pair potentials. For the logarithmic model alone there is a quantitative refinement that uses the *numbers of actual exterior labels*, not the length of the host.

Let L and R count selected labels strictly left and right of the free block, and let J(c) be the cost at the cut after c low labels. For 1≤c<m,

    J(c+1)-2J(c)+J(c-1) ≤ -f_(c+L) - f_(m-c+R).

To see this, in the preceding proof replace an entire infinite exterior ray by the L or R closest sites. These maximize the exterior compensation: f_b-f_(b+1) decreases strictly with b because f(x)=log(1+d/x) has increasing derivative. Their truncated telescopes leave exactly the two displayed terms. Both inequalities are attained simultaneously if the chosen exterior sites fill the nearest L and R positions on their respective sides. This is a sharp pointwise curvature bound for prescribed exterior counts.

Write k=m+L+R. Both arguments of f in the bound are at most k−1. Subtract from J(c) its endpoint secant and the term c(m−c) f_(k−1). The remainder has nonpositive second differences and zero endpoint values, so it is nonnegative. In particular an intermediate full-gap vertex costs at least c(m−c) log(1+d/(k−1)) above the better end. If the score of each candidate vertex is perturbed by less than half of the corresponding uniform margin (m−1)log(1+d/(k−1)), every intermediate full-gap vertex remains worse than some end. This is a margin among the vertex candidates only; it does not assert that arbitrary perturbations preserve the initial continuous concavity reduction. Compare [Neményi's separate filtered-prime robustness test for one forced prefix](https://github.com/eliottcassidy2000/math/blob/88e30d1902950fc315e11ebb11817428af4fc60f/research/nemenyi-bsd-log-weighted-jet-six-competitor-margin.md).
