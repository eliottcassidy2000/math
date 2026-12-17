# A dyadic straight gap merges two terminal turn-packet endpoints

The [global ternary-register bound](https://github.com/eliottcassidy2000/math/blob/b790a118b836b7415db31f19c97447982d9c1dac/research/gilbreath-prime2-global-ternary-register-and-984-late-clusters.md) assigns four exceptional directions per alternating free-turn cluster. Some neighboring clusters can share an endpoint as well as the remainder. **Any intervening straight gap of 2^j missing turn ages merges the two adjacent ternary endpoints into one.** This yields a mixed constraint on clusters and on the boundaries of their dyadic chains.

Keep the same calibrated actual-prime terminal collar, after the same depth cut. Let C be the number of maximal clusters of consecutive free odd turns. Join consecutive clusters by an edge if all intervening turn ages are physically straight and their number is a positive power of two; let B be the number of resulting chains, including singletons. Then any prospective first failure must satisfy
```
C+B ≥ 1967.
```
This includes C≥984 when no merge is available. If all clusters belong to one dyadic chain, at least 1,966 clusters are required. The condition applies to the actual path directions, not a word supplied by a model.

## Put both endpoints in the unreflected coordinate

Write A_d(u)=[z^d](1+z)^u/(1+z+z²) over F₂. There is a reciprocity
```
A_d(u)=A_d(d+1−u).
```
Indeed, substitute z=t/(1+t) with the coefficient rule [z^d]f(z)=[t^d](1+t)^(d−1) f(t/(1+t)). The rule follows by testing monomials, so no convergence assumptions are needed. The ternary denominator becomes (1+t+t²)/(1+t)². This rigorously unwinds a reflected packet without introducing a second remainder field.

Let a cluster start at turn m and end at turn t; a turn at age a is the change between steps a and a+1. Its start endpoint has degree m−2 and its end endpoint degree t−1. Using the [even and odd two-endpoint formulas](https://github.com/eliottcassidy2000/math/blob/59af3dcee510e8c511638c8ec3f133ae3b496bf2/research/gilbreath-prime2-odd-alternating-packet-two-endpoints.md) and reciprocity, their arguments in the original coordinate i are:
```
start: i−L_m−1 if the outgoing step at m is left; i−L_m if right;
end:   i−L_t+1 if the outgoing step at t is left; i−L_t−1 if right.
```
For a singleton one can use either parity representation; these oriented formulas agree for the prescribed outgoing direction.

## Merge the gap

Suppose the next cluster starts at m'=t+g+1 with g≥1, and no physical turn occurs at the intervening ages. If the intervening direction is left, its g+1 steps decrease L by g+1. The next start endpoint therefore pairs with the old end as
```
A_d(u) + A_(d+g)(u+g),   d=t−1.
```
If that direction is right, the pair is A_d(u)+A_(d+g)(u); applying reciprocity to both gives the preceding case. For g a power of two the first pair equals A_(d+g)(u), since (1+z)^g=1+z^g. Each eligible gap uses a different start and end, so all merges may be made simultaneously even in a long chain. For a nondyadic g the same identity produces the proper submask sum with 2^popcount(g)−1 terms; we conservatively keep the two original terms there.

The [global shared remainder](https://github.com/eliottcassidy2000/math/blob/b790a118b836b7415db31f19c97447982d9c1dac/research/gilbreath-prime2-global-ternary-register-and-984-late-clusters.md) costs two in total. There are exactly C−B merges and at most 2C−(C−B)=C+B surviving exceptional endpoint pairs of row functions. Thus the cluster rank is at most 2+2(C+B). The projected actual rank is at least 6,144, and exterior terms and costly turns cost at most 3·735+4. Rearranging gives C+B≥ceil((6144−3·735−4−2)/2)=1967.

## Identity replay

```js
const b=(x,k)=>k<0?0:Number((BigInt(x)&BigInt(k))===BigInt(k));
function A(x,k){let v=0;for(let j=0;j<=k;j++)if((k-j)%3!==2)v^=b(x,j);return v;}
for(let u=-30;u<=30;u++)for(let d=0;d<=40;d++){
 if(A(u,d)!==A(d+1-u,d))throw Error('reciprocity');
 for(let g of [1,2,4,8,16,32]){
  if((A(u,d)^A(u+g,d+g))!==A(u,d+g))throw Error('left gap');
  if((A(u,d)^A(u,d+g))!==A(u+g,d+g))throw Error('right gap');
 }
}
for(let m=2;m<16;m++)for(let t=m;t<m+16;t++)for(const left of [0,1]){
 let L0=0,L=0,sum;
 for(let j=m+1;j<=t;j++)L-= ((j-m)&1)?left:1-left;
 for(let i=-15;i<=15;i++){
  sum=0;let a=0;
  for(let j=m;j<=t;j++){
   if(j>m)a-=((j-m)&1)?left:1-left;
   sum^=b(i-a-1,j-1);
  }
  const out=((t-m)&1)?1-left:left;
  if(sum!==(A(i-L0-(left?1:0),m-2)^A(i-L+(out?1:-1),t-1)))throw Error('endpoint');
 }
}
```

The archive transfers were the [dyadic first-hit shells](https://github.com/eliottcassidy2000/math/blob/d0dcee201eea24e42e2f4b9e37a5247174c9e865/research/gilbreath-prime2-shiu-forces-named-dyadic-shells.md), the [Mac Lane signed overlap](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923), and the [natural numbers with halves/odd-even separation in the moving boundary](https://github.com/eliottcassidy2000/math/blob/main/research/four-zero-diagonal-rank-and-gilbreath-first-arrival.md). Here coalescing two seams works only at an exact dyadic gap. The result still leaves the arithmetic exclusion of the surviving irregular chains on genuine consecutive primes.
