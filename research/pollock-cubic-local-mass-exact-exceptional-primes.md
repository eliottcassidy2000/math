# The exceptional-prime ledger for two Pollock slots

The [previous two-slot theorem](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/05-knowledge/results/carry_prime_axes_simplex_polygonal_local_global_pollock_20261208.md) proves all congruences are solvable, despite density-zero integer sumsets. Here are the exact exceptional local counts and the finite bad-prime bank for each positive target.

Let p>3, c nonzero modulo p, f(x)=x³+cx. Write χ for the quadratic character, and count ordered solutions of f(x)+f(y)=t having at least one nonzero partial derivative. At t=0 their number is 2p−χ(−3)−2(1+χ(−3c)). At nonzero t with 27t²+16c³=0 it is p−2−χ(−1)−χ(−3). Otherwise it is p−1−χ(−3)−a_p with |a_p|≤2√p.

For zero target, the fiber consists of the line x+y=0 and conic x²−xy+y²+c=0. The conic has p−χ(−3) points; their 1+χ(−3c) intersections must be removed from both components to count regular points. For nonzero target, a singularity is affine and both inputs are critical. They must be the same root u of 3u²+c=0 (opposite roots give target zero), giving the stated discriminant condition, and there is only one node at each nonzero exceptional target. There is no projective line factor over the algebraic closure: in y=mx+b the cubic term requires 1+m³=0, the quadratic coefficient forces b=0, and the constant term then contradicts t≠0. Vertical lines and infinity do not divide the cubic either. The tangent cone is proportional to X²+Y². Projection from the node normalizes by the projective line; exclude its 1+χ(−1) rational tangent directions and the 2+χ(−3) points at infinity. In the smooth case apply Hasse and subtract those same infinity points.

Each regular solution mod p has precisely p^(k−1) lifts modulo p^k to the given target, choosing one input freely and lifting the other uniquely at each step. The p=2,3 charts from the old theorem are separate. For positive tetrahedral target N, shift the tetrahedral index to x=n+1: c=−1,t=6N. Outside 2,3, exceptional primes divide **N(243N²−4)**. For positive octahedral target N, c=1/2,t=3N/2, giving **N(243N²+8)**. A prime dividing N produces about 2p regular pairs instead of about p, and the other factor marks a node, not a line component. Neither polynomial vanishes at a positive integer N, so the exceptional bank is finite for each such N, not uniform in N.

These local counts do not solve the integer Pollock problems. Compare [Brady's theorem](https://academic.oup.com/jlms/article-abstract/93/1/244/2459335) that every integer above exp(10^7) is a sum of seven positive octahedral numbers: that genuine global cutoff is different from the finite local bank.

Replay: test all nondegenerate depressed cubics modulo primes through 150.
```js
console.log((()=>{

let tests=0, exceptional=0,zeros=0;
for(let p=5;p<=150;p+=2){let ok=true;for(let d=2;d*d<=p;d++)if(p%d===0)ok=false;if(!ok)continue;
 const m=x=>(x%p+p)%p, sq=new Set(Array.from({length:p-1},(_,i)=>m((i+1)**2))), C=x=>m(x)===0?0:sq.has(m(x))?1:-1;
 for(let c=1;c<p;c++){
  const f=x=>m(x**3+c*x), d=x=>m(3*x*x+c),N=Array(p).fill(0),R=Array(p).fill(0);
  for(let x=0;x<p;x++)for(let y=0;y<p;y++){const t=m(f(x)+f(y));N[t]++;if(d(x)||d(y))R[t]++;}
  const I=1+C(-3*c), ex=2*p-C(-3)-I;
  if(N[0]!==ex||R[0]!==ex-I)throw [p,c];
  zeros++;
  for(let t=1;t<p;t++){
    tests++;
    if(m(27*t*t+16*c**3)===0){exceptional++;if(R[t]!==p-2-C(-1)-C(-3)||N[t]!==R[t]+1)throw [p,c,t,R[t],N[t]];}
    else if(N[t]!==R[t]||((N[t]-(p-1-C(-3)))**2>4*p))throw [p,c,t,N[t],R[t]];
  }
 }
}
return {tests,exceptional,zeros};
})());
```
