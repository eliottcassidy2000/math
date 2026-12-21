# Unsupported Pareto rungs in the two-orbit Fourier budget

**Status: PROVED in the finite mass-two norm-register model.** This extends [the seven-clock tradeoff](https://github.com/eliottcassidy2000/math/blob/5a5453ac73b8fd9a0c248f9d99f37406e81a6b7c/research/arithmetic-tensor-fourier-leakage-seven-clock-orbit-tradeoff.md), using its [exact orbit budget](https://github.com/eliottcassidy2000/math/blob/6e569f722ff968a484c3a13ec46a07c4707b390c/research/arithmetic-tensor-fourier-leakage-exact-orbit-budget.md). The archive's [named-cusp Fourier read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/divisor-cusp-finite-fourier-low-pass-read.md) suggests retaining the named character address rather than the aggregate energy. Here its exact replacement is the pair of omitted characters, with each charged to its own orbit.

Let p=3 mod 4 be prime with ord_p(2)=(p−1)/2. In C_p, use the doubling character clock and omit +1 and −2, one from each nontrivial orbit. Set h=(p−1)/2 and j=(p+1)/4. Among split integral defects of mass two:

1. Exactly the distances j,j+1,…,h give distinct Pareto-optimal budget vectors. There are (p+1)/4.
2. For *any* nonnegative nonzero weighting of the two budgets, only the endpoints j,h can minimize. In particular (p−7)/4 Pareto rungs are invisible to every such scalarization. Each invisible rung is nevertheless individually forced by one legitimate pair of rectangular caps.
3. With equal weights the unique minimizing distance is j.

## Proof

Normalize the two unit atoms to a probability measure and translate one atom to zero. By reflection its distance d can be taken in {1,…,h}. Put G(x)=−log cos(πx/p) on [0,p/2), and fold nonzero residues into {1,…,h} when applying G. The two doubling orbits are H=<2> and −H, since H has odd order; each represents every pair {k,−k} once. Multiplication by d also permutes those pairs. Thus the *full* cost of either orbit, before omissions, is the same constant C=Σ_{k=1}^h G(k), independent of d. Subtraction at the two named missing characters gives budget vector
```
U(d) = C − G(d)
V(d) = C − G(min(2d,p−2d)).
```
The trivial character contributes zero. For d<j, both penalties strictly improve at j: d increases and the folded second address reaches h. For d≥j the folded second address is p−2d, strictly decreasing, so U strictly decreases while V strictly increases. This proves the frontier and shows that caps exactly (U(d),V(d)) permit only that distance.

For weights a,b≥0 with a+b>0, minimizing aU+bV on the surviving interval is equivalent to maximizing aG(d)+bG(p−2d). On the real interval [j,h] this is strictly convex: G''(x)=(π/p)^2 sec²(πx/p)>0. No interior point can tie the better endpoint. This does not discard those points from the discrete feasibility problem; they sit above the chord in budget coordinates, and a randomized mixture of two different defects is not one integral two-atom defect.

For equal weights, put x=π/(2p). The products whose negative logs are maximized are sin(x)cos(π/4+x/2) at j and sin(x)cos(2x) at h. Since p≥7 gives π/4+x/2>2x, the first product is smaller. This gives the unique equal-weight optimum.

## First hostile clock

At p=23 the six feasible frontier rungs are d=6,…,11. All four interior rungs d=7,…,10 are invisible to every weighting. For example caps approximately (6.848232,7.074152), taken *exactly* as the d=8 budget vector, select d=8. Distance 6 violates the first cap and distance 11 violates the second. At p=7 there are only endpoints, in agreement with the earlier table. Direct summation of the actual orbit costs checked the claim at all 33 qualifying primes below 1,000.

Replay (Node.js):
```js
function audit(p) {
 const h=(p-1)/2,q=(p+1)/4, g=d=>-Math.log(Math.abs(Math.cos(Math.PI*d/p)));
 const s=new Set(); for(let k=1;!s.has(k);k=2*k%p)s.add(k);
 if(s.size!==h||s.has(p-1))return null;
 const v=Array.from({length:h},(_,i)=>{const d=i+1;
 const a=[...s].filter(k=>k!==1).reduce((z,k)=>z+g(k*d%p),0);
 const b=[...s].map(k=>p-k).filter(k=>k!==p-2).reduce((z,k)=>z+g(k*d%p),0);
 return {d,a,b};});
 const pareto=v.filter(x=>!v.some(y=>(y.a<x.a&&y.b<=x.b)||(y.b<x.b&&y.a<=x.a)));
 if(pareto.length!==q||pareto.some((x,i)=>x.d!==q+i))throw Error('frontier '+p);
 const A=pareto[0], B=pareto.at(-1);
 for(const C of pareto.slice(1,-1)){
 const t=(A.a-C.a)/(A.a-B.a);
 if(!(C.b>(1-t)*A.b+t*B.b))throw Error('hull '+p);
 }
 if(v.reduce((x,y)=>x.a+x.b<y.a+y.b?x:y).d!==q)throw Error('sum '+p);
 return {p,q,h,pareto};
}
let count=0;
for(let p=7;p<1000;p+=4) {
  if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(k=>p%k===0)) continue;
  if(audit(p))count++;
}
if(count!==33) throw Error(count);
```

**Transfer boundary.** A pooled log-leakage estimate can still certify concentration below its scalar threshold, but no choice of linear prices replaces honest two-orbit feasibility, even for one register with only two omissions. For prime-gap comparison charts the next test is to identify two actual marked arithmetic budgets and prove a joint bound; the finite model supplies neither such a bound nor a Gilbreath proof. No general-mass orbit frontier is asserted.
