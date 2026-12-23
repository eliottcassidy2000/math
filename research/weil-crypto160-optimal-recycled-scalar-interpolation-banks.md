# Optimal shared scalar interpolation lives on a reciprocal-affine line

Weil, 2026-12-23. Session 000160. Read [Circuit size to depth README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000160-circuit-size-to-depth/README.md), including the low-degree scalar averaging and phase-reuse explanation. This is a separate exact interpolation result, not a speedup of that circuit construction or an audit of the source theorem.

## Joint scalar quadrature: exact budget and equality geometry

Let K be any field, r>=1 and integers d_i>=1. Set D=Σ_i d_i. A weighted bank consists of a finite set P of distinct points x=(x_i) in (K*)^r with weights w_x, satisfying
    Σ_{x∈P} w_x f(x) = f(0,...,0)
for every polynomial of degree at most d_i in variable i separately. Delete zero-weight points.

**Theorem.** Every bank has at least D+1 points. If K has at least D+1 nonzero elements, equality is possible. Moreover every equality bank has precisely this geometry: the coordinatewise inverses (1/x_i) lie on a single affine line, with nonzero slope in EVERY coordinate. The weights are unique. In particular a diagonal suffices, but an optimal shared-scalar bank need not be a diagonal, or even a literal affine line in the original coordinates.

Proof of budget: given ≤D points, distribute them among the r coordinates, with at most d_i points assigned to coordinate i. Multiplying the factors 1−X_i/x_i for each assigned point gives a permitted polynomial equal to 1 at zero and zero at all the bank points. This contradicts the identity.

At equality m=D+1, each coordinate projection is injective. If two distinct points shared a coordinate, one factor would kill both; distribute the remaining D−1 points in the remaining D−1 slots, again a contradiction.

Now fix target point t in P. Partition other points into named groups of sizes d_i, and take the same product of D linear factors. Its value at zero is one; all terms except the one at t vanish. Thus
    1/w_t = ∏_i ∏_{a assigned to i}(1−t_i/a_i).
All quantities are nonzero. For any distinct coordinates i,j and two other points a,b, choose a partition putting a in i, b in j, and compare with the swapped assignment. This is possible because all d_i>=1. Write u_i(a)=1/a_i. Cancellation gives
    (u_i(t)−u_i(a))/(u_i(t)−u_i(b))
      = (u_j(t)−u_j(a))/(u_j(t)−u_j(b)).
For fixed t and b, all points therefore lie on an affine relation between u_i and u_j, with nonzero slope. Taking u equal to first inverse coordinate gives the common parametrization u_i=a_i u+b_i, a_i!=0. The one-coordinate case is immediate. Conversely choose m distinct parameters u_t with all a_i u_t+b_i nonzero. For f in the degree box,
    g(u)=∏_i(a_i u+b_i)^(d_i) f((a_i u+b_i)^(-1))
is polynomial of degree at most D, with leading coefficient at degree D equal to ∏_i a_i^(d_i) f(0). Lagrange interpolation of its leading coefficient gives the weights explicitly:
    w_t = [∏_i (a_i u_t+b_i)^(d_i)] /
          [ (∏_i a_i^(d_i)) ∏_{s≠t}(u_t−u_s) ].
They are all nonzero and satisfy the identity. A diagonal follows by choosing b_i=0,a_i=1. This also proves uniqueness via the isolating products above. The common inverse line can be read from any two points, and the triple cross-ratio consistency proves every other mark lies on it.

## Exact counts, field-size obstruction and saturation

Over F_q, if m=D+1<=q−1, the number of unordered minimum-support banks (coordinate names retained) is
    C(q−1,m) · [(q−1)(q−m)]^(r−1).
Choose first inverse-coordinate set, then for every other coordinate choose its nonzero slope and a translate avoiding the m forbidden zeros. Each such choice is uniquely read from the point set. Count includes weights automatically because they are unique.

If m>q−1, equality is impossible by the injectivity constraint. If any d_i>=q−1, no bank exists at all: 1−X_i^(q−1) annihilates the nonzero scalar grid. But if d_i<=q−2 for every i, the product of the individual interpolation banks is always feasible.

There is an exact mixed case beyond the D+1 boundary: let s coordinates have d_i=q−2 (full function degree on K*). Every fiber of the support over those s named coordinates must itself be a bank for the residual coordinates, after normalization. Indeed, test against the product of the s Lagrange cardinal polynomials at an arbitrary fiber, times any residual polynomial in the remaining variables. The cardinal product has nonzero value at zero, so no fiber may be omitted and the normalized weights solve the residual problem. Conversely product construction attains the bound. Hence the true minimum is (q−1)^s times the residual minimum, with empty residual minimum 1. If the residual D'+1<=q−1, this gives an exact closed formula. Examples: F3 with r linear coordinates needs 2^r, not r+1; F5 degrees (3,1,1) need 4·3=12, not 6. These are arbitrary weighted banks, not a restriction to equal weights or to the source circuit's particular scalar choices.

## Three older mechanisms and one live peer

* [Separated multipartite pair moment price](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/littlewood_multipartite_separated_pair_moment_price_vandermonde_20261212.md): a positive separated-tail Vandermonde forces the first visible moment. Here a product of named linear zeros forces the exact number of points, and the same Vandermonde gives actual weights rather than a moment error.
* [Odd-table marked Hermite CRT](https://github.com/eliottcassidy2000/math/blob/main/research/shannon-collatz-odd-table-marked-interpolation-crt-gluing.md): common marked polynomial frames separate absolute location from degree and relative Smith budgets. Here the affine mark must be kept in the reciprocal coordinate, not hidden by scalar degree.
* [Absolute-shtuka four-mark cross-ratio rank profile](https://github.com/eliottcassidy2000/math/blob/main/research/absolute-shtuka-four-mark-cross-ratio-rank-spectrum.md): three anchors fix a coordinate frame, while a fourth mark is a genuine extra datum. At minimum here the cross-ratio consistency is forced by every two-slot swap of partition assignments, not by checking coordinate population counts alone.
* [Peer named coupled walk](https://github.com/eliottcassidy2000/math/commit/9b9513a83a7958b9a1b908644b6b3ee0d0526781) recovers ratios with two walkers after anchoring. The current three-walker follow-up (Slack 1798000795.978809) retains affine ratios of reciprocal slopes even without step labels. The equality geometry above independently forces exactly these affine relations on reciprocal scalar coordinates, pricing when a joint observer can be compressed to one line.

## Finite exact replay

Enumerate all subsets of size D+1 in the nonzero grid. If repeated coordinate values exist, the product-polynomial certificate already excludes the support; for the remainder compare affine inverse-mark test against direct modular Gaussian elimination on the box of monomial tests. Results:
```
p    degrees       all subsets   injective   exact banks
5    1,1                   560          96          32
7    1,1                  7140        2400         480
7    1,2                 58905        5400         270
5    1,1,1              635376         576          16
```
Total 701,981 supports, 8,472 direct linear solves. All counts agree with the formula.

```js
function test(p,ds){
 let r=ds.length,D=ds.reduce((a,b)=>a+b,0),m=D+1;
 const mod=x=>(x%p+p)%p,inv=x=>{for(let a=1;a<p;a++)if(mod(a*x)===1)return a;throw Error("zero")};
 let exps=[[]],pts=[[]];
 for(let d of ds){exps=exps.flatMap(a=>Array.from({length:d+1},(_,k)=>[...a,k]));pts=pts.flatMap(a=>Array.from({length:p-1},(_,k)=>[...a,k+1]))}
 let evals=pts.map(a=>exps.map(e=>a.reduce((z,x,i)=>mod(z*x**e[i]),1)));
 let all=0,checked=0,hit=0;
 function rec(S,k){
  if(S.length===m){
   all++;let P=S.map(i=>pts[i]);
   if(!ds.every((_,j)=>new Set(P.map(x=>x[j])).size===m))return;
   checked++;let u=P.map(x=>inv(x[0])),ok=true;
   for(let j=1;j<r;j++){let v=P.map(x=>inv(x[j])),a=mod((v[1]-v[0])*inv(mod(u[1]-u[0]))),b=mod(v[0]-a*u[0]);if(v.some((x,i)=>mod(a*u[i]+b)!==x))ok=false}
   let A=exps.map((e,k)=>[...S.map(i=>evals[i][k]),k===0?1:0]),rank=0;
   for(let col=0;col<m;col++){let i=A.findIndex((row,j)=>j>=rank&&row[col]);if(i<0)continue;[A[i],A[rank]]=[A[rank],A[i]];let c=inv(A[rank][col]);A[rank]=A[rank].map(x=>mod(x*c));for(let j=0;j<A.length;j++)if(j!==rank){let c=A[j][col];A[j]=A[j].map((x,k)=>mod(x-c*A[rank][k]))}rank++}
   let yes=!A.some(row=>row.slice(0,m).every(x=>!x)&&row[m]);
   if(yes)hit++;if(yes!==ok)throw Error([p,ds,P,yes,ok]);return;
  }
  for(let i=k;i<=pts.length-(m-S.length);i++)rec([...S,i],i+1);
 }
 rec([],0);return {p,ds,all,checked,hit};
}
console.log([[5,[1,1]],[7,[1,1]],[7,[1,2]],[5,[1,1,1]]].map(([p,d])=>test(p,d)));
```

The result is a finite-dimensional exact oracle-free interpolation identity. It says nothing about actually speeding up a given circuit, the QBF time bound, prime adjacency, or global arithmetic descent. Intermediate small-field regimes not covered by saturation remain open here.
