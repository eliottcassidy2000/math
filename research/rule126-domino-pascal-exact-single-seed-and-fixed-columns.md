# Rule 126: a nonlinear fixed-seed control with provably aperiodic columns

Rule 126 emits 1 exactly when its three inputs are not all equal. Wolfram's [sequence examples](https://files.wolframcdn.com/pub/www.wolframscience.com/nks/nks-nts-ch12.pdf#page=63) include its powers-of-two signal, and the [atlas](https://atlas.wolfram.com/01/01/126/01_01_13_126.html) displays the single-seed orbit. The following proof gives a domino factorization of its rows, an exact population formula and a consequence for *every* fixed spatial column.

Start with a single 1 at the origin. The center is exactly the indicator of t=2^j−1, for j≥0. Each fixed spatial column has infinitely many live times but zero limiting live density. Thus none of the columns is eventually periodic. Rule 129, the color conjugate, gives the analogous limiting density one from the same single-black seed, with each column also not eventually periodic. The argument isolates why aperiodicity alone is much weaker than the Rule 30 balance prize.

## The dyadic domino recursion

Write D_t for the row from a domino at sites 0 and 1. At t=L−1 for dyadic L, the live sites are the full interval [−L+1,L]. This is true for L=1. The next layer leaves just two dominoes, starting at −L and +L: triples entirely inside or outside the interval die, while the two cells at either interface survive. The resulting lobes follow independent copies of D_s for 0≤s≤L−1. In fact until the last update their bounding supports are at distance at least 3, so no update triple touches both lobes. At the last time they have just become adjacent. At s=L−1 they form the full interval [−2L+1,2L]; this proves the induction and also proves the two-copy recursion for all t=L+s in that block.

That recursion is exactly the dyadic split of Rule 90 on a singleton, with each live site replaced by itself and the next site to its right. Formally the Rule 90 row is the support of (X+X⁻¹)^t mod 2. Its binary factors split by shifts ±L at the largest dyadic bit L. The Rule 90 supports at fixed t all have the parity of t, so the dominoes are disjoint. Thus the population for D_t is 2^(1+popcount(t)). This relates Rule 126 to the same Pascal structure as Gilbreath parity, but by a factorization on these specific initial states, not an assertion that arbitrary Rule 126 rows or integer differences evolve linearly.

## The single seed and its stationary columns

The initial rows at t=0,1 are single and triple intervals. Suppose at t=L−1 the single-seed row is the full [−L+1,L−1] for dyadic L≥2. The next step again gives two dominoes, now starting at −L and L−1. At t=L+s they follow D_s independently for 0≤s≤L−2. At time 2L−2 the support intervals have just one vacant cell between them, at the origin, with both its neighbors live. In the last update only the origin has a triple seeing both lobes: its inputs have form 101, which Rule 126 sends to 1. The other output cells agree with the independent evolutions. Therefore the union at t=2L−1 is a full [−2L+1,2L−1], with a one-cell overlap at the origin rather than a mod-two cancellation. This proves the center formula and the exact single-seed population
`2^(1+popcount(t)) − 1_{t+1 is a power of two}`.
The number of occupied spacetime cells with 0≤t<2^m is consequently 2·3^m−m−1.

For fixed x, finite propagation from the two restarting dominoes makes that site empty whenever L≤t<L+(L−1−|x|). Thus at most |x|+1 times per dyadic block [L,2L−1] can be occupied, while all sufficiently large reset rows contain x. There are infinitely many 1s but O_x(log T) through time T. For Rule 129, complement the background and seed: under Rule 126 a lone 0 in an all-one background gives exactly the same triple of ones at time 1 as a lone 1 in the zero background. From time 1 the Rule 129 single-seed row is therefore the sitewise complement of Rule 126's. This gives density one and infinitely many zeros at every fixed site. Neither rule is being used to infer the actual Rule 30 center. The missing transfer is precisely the dyadic reset of a solid interval into independent dominoes.

## Replay

```js
const N=2048, mid=BigInt(N+2), bit=1n<<mid, cap=(bit<<BigInt(N+3))-1n;
const F=x=>(((x<<1n)|x|(x>>1n))^((x<<1n)&x&(x>>1n)))&cap;
const G=x=>cap^F(cap^x); // color conjugate, Rule 129, checked strictly inside boundary
const H=x=>(x<<1n)^(x>>1n);
const wt=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
let y=bit,d=bit|(bit<<1n),r=bit,p=bit,total=0;
for(let t=0;t<N;t++){
 const full=((t+1)&t)===0, pop=wt(BigInt(t));
 if(Boolean(y&bit)!==full||wt(y)!==2**(pop+1)-Number(full))throw Error(["single",t]);
 let e=0n;for(let z=p;z;z&=z-1n){
   const i=(z&-z).toString(2).length-1;
   const j=BigInt(i);
   e|=3n<<j;
 }
 if(e!==d)throw Error(["domino",t]);
 if(t>0&&((y^r)&bit)!==bit)throw Error(["conjugate",t]);
 total+=wt(y);y=F(y);d=F(d);r=G(r);p=H(p);
}
if(total!==2*3**11-12)throw Error(["total",total]);
console.log(total); // 354282
```
