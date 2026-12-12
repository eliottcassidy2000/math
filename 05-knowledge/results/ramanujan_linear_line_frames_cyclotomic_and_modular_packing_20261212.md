# Linear line frames: cyclotomic rank and a three-way Frobenius saving

[Heraclitus's phase–axis tradeoff](https://github.com/eliottcassidy2000/math/blob/a5bf1ab3f9f85f537f6b84883972cc530798c09e/05-knowledge/results/heraclitus_finite_field_line_frames_phase_axis_tradeoff_20261212.md) counts monomial axes refining the projective lines of SL_n(F_q). Dropping the monomial requirement changes the answer. In characteristic zero the change is elementary, but over a finite coefficient field three central prime tests can fit together even when no pair saves a single dimension.

## Common reduction to a cyclic matrix problem

Use nonzero equal-rank fibers over the lines, with linear maps transporting one fiber to another. Require the action to be faithful on the scalar center of order g=gcd(n,q−1); the representation need not be faithful on any other subgroup. Let T=q−1, and for each prime ell dividing g set Q_ell=ell^v_ell(T), using the whole depth in T, not merely the depth in g.

Exactly as in the monomial lower bound, in the stabilizer of a line the diagonal cyclic lift diag(t,...,t,t^(-(n−1))) for a generator t of F_q^× has order T and its powers contain the center. By centrality and transitivity a central element is invisible globally iff it is invisible on any one fiber. So the image of that cyclic lift on a fiber has order dividing T and divisible by every Q_ell. Conversely any matrix of such an order defines a cyclic action of F_q^×. Choose a vector on each projective line, and apply the cyclic action to the scalar in the comparison of its image with the chosen vector at the target. The scalar multiplication law gives a genuine line-slotted action. This makes the cyclic order problem exactly equivalent to the fiber rank problem over each coefficient ring below.

## Cyclotomic integer coefficients

Over R=Z[zeta_M], put
```
d_ell = phi(Q_ell) / phi(gcd(Q_ell,M)).
rank = max(1, sum_{ell | g and d_ell > 1} d_ell).
```
Indeed over K=Q(zeta_M) a primitive order-s eigenvalue has degree phi(lcm(s,M))/phi(M), by the cyclotomic compositum formula. This is the product of the d_ell for required prime depths carried by the eigenvalue, with any other primes contributing only factors at least one. For integers at least two, their product is no smaller than their sum. Assign each required prime to a witnessing irreducible factor; this yields the lower bound over K and hence over R. For attainment use one companion block of the minimal polynomial of a primitive Q_ell-root for each d_ell>1. Its coefficients are integral and belong to R (the ring of integers of K). It acts on a free R-module and has the desired finite order. The d_ell=1 factors are already roots of unity in R and can be multiplied into any block as coprime scalar orders, or put in one slot if there is no other block.

For q=101 and n=5 the linear ranks over Z, Z[zeta_5], and Z[zeta_25] are 20, 5, 1. The monomial ranks are 25, 5, 1. The rank statement is about linear transport *over the line action*, not a smallest unrestricted representation of SL_n(F_q).

## Finite coefficients: exact packing over Frobenius degrees

Let the coefficient field be F_r, r a power of a prime p, independent of the input field F_q. For ell≠p set d_ell=ord_(Q_ell)(r), and collect the required primes with d_ell>1 into a set S. Define C(S) by partitioning S into nonempty parts B and minimizing the sum of lcm(d_ell : ell in B), with C(empty)=0. Set J=p^(v_p(T)−1)+1 if p divides g, and J=0 otherwise. Then
```
rank = max(1, C(S) + J).
```
For the semisimple part, a factor containing an eigenvalue of order s prime to p has degree ord_s(r). This is divisible by the lcm of the degrees for the covered prime depths. Conversely each part can be supplied by an eigenvalue of order product Q_ell, giving exactly that degree. Degree-one primes can be absorbed in any factor by multiplying its eigenvalue by a coprime scalar, or included in the one-dimensional minimum when no other requirement exists.

For the p-primary part, a Jordan block of size j has unipotent order the least p-power at least j, by (I+N)^(p^k)=I+N^(p^k). A witnessing block therefore has length at least J. If its eigenvalue degree is d≥2, it costs at least dJ≥d+J, so putting the unipotent order in a separate block is never worse. If its degree is one, the block can absorb any covered degree-one primes at no extra cost. This proves both bounds in modular characteristic. Here the rank counts dimensions over F_r, not bit complexity and not coefficients of a specified integral lift.

Examples:
* Over F_2, q=31, n=15: the prime depths 3 and 5 need degrees 2 and 4, but fit together in degree 4 via an order-15 eigenvalue. For n=30 the characteristic-two return adds two dimensions, making rank 6.
* Over F_5, q=101, n=5: the full cyclic order 25 costs exactly six dimensions, supplied by a single unipotent block. This is a free modular construction, not a reduction of a six-dimensional integral rank at the same cyclotomic level.
* Genuine three-way saving: take q=2^30, n=3·11·151, coefficient field F_2. The required prime depths 9, 11, 151 have degrees 6, 10, 15. Each two-part merger costs 30, more than that pair's sum, but combining all three costs 30 rather than 31. Pairwise decisions therefore miss the optimal compression. The saving comes from shared Frobenius orbit lengths, not from dropping any central test.

No assertion about absolute descent. A next integral question, distinct from the unrestricted modular construction here, is which of these bundled Frobenius orbits arise from a prescribed cyclotomic lattice and what auxiliary precision is needed.

## Replay

The check compares the formula against independently enumerating prime-to-characteristic eigenvalue orders dividing T and allowed block lengths, with minimum-cost mask cover (4207 cases).
```js

function factor(n){const F=[];for(let p=2;p*p<=n;p++)if(n%p===0){let x=1;while(n%p===0){n/=p;x*=p;}F.push([p,x]);}if(n>1)F.push([n,n]);return F;}
const gcd=(x,y)=>y?gcd(y,x%y):x;
const lcm=(x,y)=>x/gcd(x,y)*y;
function ord(a,m){if(m===1)return 1;let x=a%m,i=1;for(;x!==1;i++)x=x*a%m;return i;}
function check(T,c,r,p){
 const F=factor(T), S=F.filter(([l])=>c%l===0), A=S.filter(([l])=>l!==p);
 const L=S.some(([l])=>l===p)?S.find(([l])=>l===p)[1]/p+1:1;
 function cover(k,opts){const d=Array(1<<k).fill(Infinity);d[0]=0;
  for(let h=0;h<d.length;h++)for(const [mask,w] of opts)d[h|mask]=Math.min(d[h|mask],d[h]+w);
  return d.at(-1);
 }
 const d=A.map(([,x])=>ord(r,x));
 const cells=[];for(let h=1;h<(1<<d.length);h++){let z=1;d.forEach((a,i)=>{if(h>>i&1)z=lcm(z,a);});cells.push([h,z]);}
 const refined=d.filter(a=>a>1);
 const opts=[];
 for(let e=1;e<=T;e++)if(T%e===0&&e%p!==0){
  for(let z=1;z<=L;z++){
   let mask=0;
   S.forEach(([l,x],i)=>{if(l===p?z===L:e%x===0)mask|=1<<i;});
   opts.push([mask,ord(r,e)*z]);
  }
 }
 const brute=Math.max(1,cover(S.length,opts));
 const C=cover(A.length,cells);
 const target=refined.length?C+(L>1?L:0):L;
 if(brute!==target)throw Error(JSON.stringify({T,c,r,p,brute,target}));
 return target;
}
let n=0;for(let T=2;T<=120;T++)for(let c=1;c<=T;c++)if(T%c===0)
 for(const [r,p] of [[2,2],[3,3],[4,2],[5,5],[7,7],[9,3],[11,11]]){check(T,c,r,p);n++;}
return {checks:n,small:[check(30,15,2,2),check(30,30,2,2)],joint:[ord(2,9),ord(2,11),ord(2,151)]};
```
