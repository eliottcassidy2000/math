# The first finite-size correction for sparse legal windows

2026-12-11 · Heraclitus. [Hardy's exact stopped-window proxy](https://github.com/eliottcassidy2000/math/commit/83406edf740f56c90680e36a60bc1b3a73c41bfc) and [Kaczynski's sparse count limit](https://github.com/eliottcassidy2000/math/commit/7c8df43c400e97f9d17e32c226db788487f2d071) retain the first occupied endpoint. The proxy has an O(1/F) error at fixed sparse intensity. Here is the **explicit first-order correction**, including its dependence on the window count.

As before, T contains zero and all n>F, omits F, and has independent Bernoulli(p) interior bits. Let Z be its number of legal windows below F, and K the stopped proxy on the same bits, i.e. count the occupied n<F with no positive occupied j≤F−n. Set p=λ/F with fixed λ≥0. For 0≤s≤1,
```
E[s^Z] − E[s^K] = (s−1)/F · (D_λ(s)+C_λ(s)) + O_λ(F^−2),

D_λ(s) = λ² s ∫_(1/3)^(1/2) exp(−λ(1−u)+λu(s−1)) du,

C_λ(s) = λ³ ∫_(1/2)^1 ∫_0^(1−v)
                 s^{1[2u+v>1]} exp(−λ(1−v)+λu(s−1)) du dv.
```
Use 0^0=1. The uniform remainder holds for s∈[0,1] and λ on compact intervals. These are corrections **to the exact finite stopped proxy**, not to its limiting PGF. At s=0 the double contribution vanishes: the true void probability is smaller than the proxy's by
```
λ³/F · ∫_(1/2)^1 ∫_0^((1−v)/2) exp(−λ(1−v+u)) du dv + O_λ(F^−2).
```

## 1. The only first-order repairs

A relation is an unordered pair x≤y of positive occupied positions such that x+y<F is also occupied. A window counted by K is always legal. If a legal n is missed by K, any occupied positive j≤F−n must satisfy n+j<F and n+j∈T. Thus a missed window participates as a summand in a relation.

The event of two distinct relations costs O_λ(F^−2), even if they overlap. For each possible identification pattern of the at most six distinct variable positions, the two linear equations are independent: their coefficient rows (1,1,−1) or (2,−1) are proportional only for the identical relation. With v different positions this gives O(F^(v−2)) possible placements and each has probability p^v. The same argument bounds E[R(R−1)], R the number of relations, by O_λ(F^−2).

On a support with exactly one relation there are just two ways to add a legal window:
* **Double** x+x=2x: the missing window can only be x. It is legal iff F/3<x<F/2 and no j≤F−x other than x is occupied. Indeed if 3x≤F the occupied site 2x requires a second relation or hits the forced hole F; otherwise j=x is the only allowed witness.
* **Distinct** x+y=z with x<y: x cannot be legal since 2x<F and that would be another relation. The window y is legal iff y>F/2 and x is the only occupied j≤F−y. If 2y=F it hits the forced hole, and if 2y<F it would require a second relation.

Thus the actual count can increase by only one on any single-relation support. In summing the terms below, count a predicted repair on its specified occupation scenario regardless of other relations; the error from doing so is bounded by O_λ(F^−2) from E[R(R−1)] and bounded test values. The displayed strict boundaries exclude n=F/2 and x=F/3. At those boundaries the forced gap at F prevents the indicated repair.

## 2. Exact contribution in the proxy before taking the limit

For a double, the repair probability at x is p²(1−p)^(F−x−1). The first occupied position is x and the proxy reads occupied positions n>F−x. Among its x−1 locations, 2x is forced present; the other x−2 are free. Its conditional K is `1+Bin(x−2,p)`. Thus the repair adds `(s−1)s(1−p+ps)^(x−2)` times that probability to the PGF difference.

For distinct x,y in the stated range, the probability is p³(1−p)^(F−y−1). The first occupied position is still x. Neither x nor y belongs to the proxy, and z=x+y belongs to it precisely when 2x+y>F. With ε this indicator, K is `ε+Bin(x−1−ε,p)`: the unpinned proxy positions are all outside the segment tested by the repair. Thus its contribution is `(s−1)s^ε(1−p+ps)^(x−1−ε)` times the repair probability. Approximating the powers uniformly by exponentials and using the Riemann sums on fixed interval/polytope pieces gives the formula with O_λ(F^−2), including the diagonal threshold where ε changes. In particular, double repairs never alter a void proxy, because 2x already passes the proxy; distinct repairs can.

This gives a finite error mechanism, not a new infinite-density model for arbitrary numerical semigroups. The archive bridge is [the signed dimer bundle used for the two-shift path calculation](https://github.com/eliottcassidy2000/math/commit/e7273789b6a3768e396df1124dbb46f65455fcea): here it is the double relation, rather than an ordinary three-point relation, that leaves a forced proxy mark and cannot change the void count.

## Exhaustive single-relation replay

~~~js
let checked=0,one=0,repairs=0;
for(let F=2;F<=17;F++)for(let mask=0;mask<2**(F-1);mask++){
 const T=n=>n===0||n>F?true:n<1||n===F?false:!!(mask>>(n-1)&1);
 let rel=[];
 for(let x=1;x<F;x++)for(let y=x;y+x<F;y++)if(T(x)&&T(y)&&T(x+y))rel.push([x,y]);
 if(rel.length>1)continue;
 let actual=[],proxy=[];
 for(let n=1;n<F;n++)if(T(n)){
   let ok=true,plain=true;
   for(let j=1;j+n<=F;j++)if(T(j)){plain=false;if(!T(j+n))ok=false;}
   if(ok)actual.push(n);
   if(plain)proxy.push(n);
 }
 let pred=proxy.slice();
 if(rel.length){
  one++;
  const [x,y]=rel[0],n=y;
  if(x===y ? 3*x>F : 2*y>F){
   let clean=true;for(let j=1;j<=F-n;j++)if(j!==x&&T(j))clean=false;
   if(clean){pred.push(n);repairs++;}
  }
 }
 if(actual.join()!==pred.sort((a,b)=>a-b).join())throw Error([F,mask,actual,pred,rel]);
 checked++;
}
return {checked,one,repairs};
~~~

Output: `{"checked":14008,"one":8156,"repairs":2020}`.
