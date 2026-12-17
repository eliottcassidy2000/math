# A prime-2 wall failure forces 1,311 free odd turns on every causal route

The [straight terminal-ray tariff](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-terminal-straight-ray-odd-toll-rank-tariff.md) loses its single opposite triangle at a turn. A route-dependent Pascal basis recovers an exact replacement. On the actual prime prefix with certified width-8192 parity rank, **every** larger-parent route to a nonbinary wall cell at depth ≥134,482,470 and with supporting primes below 4·10^18 must make at least **1,311 free odd turns**. A free odd turn changes step direction while the three consecutive route heights are the same odd integer and both sibling tolls are zero. This is a necessary condition, not an exclusion of those routes.

## A Pascal basis that follows an arbitrary path

Start at a source site and grow the ancestor intervals along a path, [L_m,R_m] of length m+1. Each growth adds one endpoint, left or right. Let w_m be the parity of the path's height when the interval has length m+1. For an index i in the final interval, the original top parity b_i satisfies
```
b_i = w_0 + Σ_(m≥1) w_m B_m(i)       in F₂,
B_m(i) = binom(i−L_m,m)     if step m adds the right endpoint,
B_m(i) = binom(R_m−i,m)     if step m adds the left endpoint.
```
The ordinary binomial polynomial is used at integer arguments, including negative ones.

Proof: at the m-th evaluation, Δ^m B_m at L_m is 1. At an earlier h<m, the right-growth atom evaluates to binom(L_h−L_m,m−h). Its top argument counts the number of left steps from h+1 to m, strictly less than m−h because the last step was right, hence zero. The left-growth atom evaluates to binom(R_m−L_h−h,m−h); here the top argument counts right steps and the last step was left. Later evaluations annihilate every lower degree atom. Thus the basis is diagonal on the marked evaluations. A finite interval is determined by its path marks: the next mark has a unit coefficient at the newly added endpoint. This proves the formula on exactly the physical source sites, with no assumed global polynomial interpolation of the primes.

On any consecutive block of growth steps with unchanged direction and all w_m=1, its origin L_m (or R_m) is fixed. Pascal telescoping in F₂ replaces the sum of B_m over that block by **two** translated or reflected ordinary Pascal atoms:
```
Σ_(m=a)^b binom(y,m) = binom(y−1,b) + binom(y−1,a−1) mod 2.
```
Each atom has rank at most two on a width-P dyadic rectangle, including a rectangle whose row starts advance by 2P rather than P. Lucas splits the low and high digit, with at most one carry cut splitting the columns into two rank-one pieces. The reflected coordinate has the same two-piece bound.

## How many changes can pay for the rank?

Let F be the count of odd sibling tolls. Then F is the count of adjacent changes in w_0,…,w_d, because the parent and child parities differ by exactly the sibling parity. Let V be the number of direction changes between consecutive growth steps m,m+1 for which w_m=w_(m+1)=1. Let T be total integer sibling loss. The number of active blocks of unchanged direction and value 1 is at most
```
V + floor(F/2) + 1.
```
Therefore the rank of the actual top parity rectangle is at most
```
w_0 + 4(V + floor(F/2) + 1).
```

Now subtract from V those active turns whose two adjacent sibling tolls are not both zero. Any positive *even* toll touches at most two turns and costs at least two. The total number of affected turns of this type is at most T−F. An *odd* toll can touch an active turn only as the first of the two tolls and only when it changes w from 0 to 1; there are at most ceil(F/2) of those. Thus, if the rectangle has rank r,
```
free odd turns ≥ ceil((r−w_0)/4) − 1 − T.
```
The odd-toll count cancels out of the final inequality. Positive losses cannot hide an unbounded number of turns.

Use the [actual-prime two-selector anchor at width 8192](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-two-selector-8192-physical-collar-mass.md): its pure bank at phase zero supplies rank r=8192 within that prefix, using stride 2P. The entire bank lies in the source interval of every wall cell under consideration. The [published prime-gap census](https://www.ams.org/mcom/2014-83-288/S0025-5718-2013-02787-1/S0025-5718-2013-02787-1.pdf) bounds each source half-gap by 738. A larger-parent path has height loss exactly the sum of its siblings, so for a putative wall height ≥2 it has T≤736. Consequently the bound is 2048−1−736 = **1,311**. The [2048-column anchor](https://github.com/eliottcassidy2000/math/blob/401ea0161e313fb06e56e8e5883113570c5208dd/research/gilbreath-prime2-every-later-edge-2048-parity-budget.md) already gives 143 active turns after its shorter verified prefix, but not a positive free-turn floor at height cap 738.

An individual free odd turn is a literal three-cell motif in the row at the start of the two moves: (0,h,h) or (h,h,0) with h odd. Its chosen path keeps h on both subtractions while the two unused siblings are zero. This is a geometric restriction on the integer path, not just an odd-cell density bound. The next proof step must bound how such free corners can be arranged in a genuine prime cone. Neither a height budget alone nor saying the route is usually straight does this.

## Small independent interpolation replay

```js
const B=(x,j)=>(BigInt(x)&BigInt(j))===BigInt(j)?1:0;
for(let d=1;d<=8;d++)for(let mask=0;mask<2**d;mask++){
 let l=0,r=0,L=[0],R=[0],D=[0];
 for(let m=1;m<=d;m++){
  let right=(mask>>(m-1))&1;
  if(right)r++;else l--;
  L.push(l);R.push(r);D.push(right);
 }
 for(let a=0;a<2**(d+1);a++){
  const b=i=>(a>>(i-l))&1;
  let w=L.map((k,m)=>{let x=0;for(let j=0;j<=m;j++)if(B(m,j))x^=b(k+j);return x;});
  for(let i=l;i<=r;i++){
   let x=w[0];for(let m=1;m<=d;m++)if(w[m])x^= D[m]?B(i-L[m],m):B(R[m]-i,m);
   if(x!==b(i))throw Error(JSON.stringify({d,mask,a,i,w}));
  }
 }
}
```

The structural inputs are the [straight tariff above](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-terminal-straight-ray-odd-toll-rank-tariff.md), the [Collatz first-hit route budget](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42e/research/collatz-first-hit-endpoint-budget-local-law.md), and the [Mac Lane gluing distinction](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923): changing the bracket or address does not cancel an actual charged overlap. Here a path may turn freely, but that very freedom has an observable integer motif.
