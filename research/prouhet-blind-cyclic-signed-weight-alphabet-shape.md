# Weight alphabets of the same size can have different cyclic wheel budgets

Fix a cyclic target Z/p^h, m groups, and a survivor threshold s. Every chosen surviving group independently receives an allowed unit weight from a fixed alphabet A. Require each permitted sum to be uniform on an equally weighted list of N boards. Write r=m−s+1. The [consecutive-band bound](https://github.com/eliottcassidy2000/math/blob/8cd7f66a37100ab3776e705ecf6a2c95dcaed45f/research/prouhet-blind-cyclic-wheel-unknown-unit-weights.md) depends on the alphabet size, but the budget itself need not.

**General lower bound.** Let l be the number of distinct residues modulo p represented by A. Then p^(h−1+ceil(lr/(p−1))) divides N.

**Strict example.** With p=7,h=1,m=3,s=1, the alphabet {1,2} needs exactly **7 boards**. The equally large signed alphabet {−1,1} needs **at least 21** and at most 49. The 14-board candidate is excluded even for nonlinear lists with repeats.

## The cardinality part

Select nonnegative representatives 0,a_1,...,a_l modulo p^h with distinct residues modulo p. Choose coefficients c_i in Z_p such that C(w)=1+sum_i c_i w^(a_i) vanishes to order at least l at w=1. The system for c_i is invertible modulo p: write the equations in the basis binom(a_i,j), 0≤j<l, and its determinant is a Vandermonde times units 1/j!. Thus the coefficients exist over Z_p.

Work in R=Z_p[z]/(1+...+z^(p^h−1)), with T=1−z. For each board x take the product of factors
```
1 + t_i sum_j c_j z^(a_j x_i).
```
Sum over boards. The resulting multi-affine F(t) has degree at most s−1, since every higher coefficient is a linear combination of vanishing uniform character histograms in R. On t_i in {1,1+T^l}, each factor is in (T^l) by the divisibility of C, so grid values lie in (T^(lm)). Take finite differences to divide out T^(l|I|) from coefficient I after translating t by 1; T is a nonzero divisor. Evaluating back at t=0 puts N in (T^(lr)). The [cyclic integer-intersection calculation](https://github.com/eliottcassidy2000/math/blob/73198d3228e724bae91ee3ad9aae8532d9c2a5fa/research/prouhet-blind-unit-weight-cyclic-prime-power-board-bound.md) now gives the claimed divisor. Thus consecutive weights are not needed for this lower bound.

## The shape part

For signs, two subsets whose symmetric difference has size at least s yield orthogonal vectors (exp(2πi sum_A x_j/p^h)) indexed by the boards: their inner product is the signed Fourier read on the symmetric difference. Hence N is at least the maximum size of a binary length-m code of distance s. In particular at s=1 it is at least 2^m; one p-board round over F_p is possible exactly when 2^m≤p, since powers of two on one uniform label give all signed coefficients nonzero. This is the [distinct-subset-sums criterion](https://www.impan.pl/shop/publication/transaction/download/product/83659#page=1). For any odd p, sliding windows can put floor(log2 p) groups on one window with multipliers 1,2,4,...: no nonempty signed sum in that bin vanishes mod p. This gives the upper power p^(h−1+ceil(r/floor(log2 p))). Combining with the cardinality bound makes it exact for p=3 and p=5 at all thresholds and precisions.

At p=7,m=3,s=1, every pair of board rows agrees on at least one signed direction: the 8 subset sums of their difference cannot all be distinct among 7 residues. There are 13 signed directions up to negation. If N=14, each direction partitions the boards into 7 pairs, so summed over directions there are 91 collision incidences, exactly the total number of board pairs. Every pair must therefore agree on **exactly one** direction. Repeated boards would agree on all 13 and cannot occur.

Translate one board to zero. The other board differences must lie in the 192 vectors in F₇³ annihilated by exactly one of the 13 directions. Connect two vectors if their difference is again of this type. The full difference graph on F₇³ has clique number 9 (exact coloring-bound search below; by translation, all cliques can be taken to contain zero). In particular 14 is impossible. An explicit 9-clique is (0,0,0),(2,1,0),(4,2,0),(0,3,1),(2,4,1),(4,5,1),(3,2,3),(2,6,4),(1,3,5). This is a clique witness, **not** a uniform sampler. Two independent variables U,V give the 49-board sampler (U,2U,V). For the positive alphabet, (U,U,U) already works with seven boards since each nonempty weighted sum has coefficient between 1 and 6. The exact signed minimum between 21 and 49 is not settled here.

All counts concern synthetic boards, not selected primes.

## Exact replay

At each clique node the greedy coloring is a proper coloring of the remaining candidates into independent sets. Searching the candidate order backwards makes the color label a valid upper bound for every remaining prefix, so the pruning is exhaustive.

```js
const p=7, D=[], B=[];
const reduce=(x,y)=>x.reduce((s,a,i)=>s+a*y[i],0);
for(let j=1;j<27;j++){let a=[j%3,Math.floor(j/3)%3,Math.floor(j/9)%3].map(t=>t===2?-1:t);if(a.find(Boolean)===1)D.push(a);}
const good=(v)=>D.reduce((s,a)=>s+(reduce(v,a)%p===0),0)===1;
for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++)if(good([a,b,c]))B.push([a,b,c]);
const g=B.map(x=>B.reduce((t,y,j)=>good(x.map((a,i)=>a-y[i]))?t|(1n<<BigInt(j)):t,0n));
const I=new Map(B.map((_,i)=>[1n<<BigInt(i),i]));
let best=0,visits=0;
function clique(P,n){
 visits++; if(n>best)best=n;
 const cand=[],bound=[];let W=P,color=0;
 while(W){color++;let U=W;while(U){const a=U&-U,v=I.get(a);cand.push(v);bound.push(color);W^=a;U=(U^a)&~g[v];}}
 for(let i=cand.length-1;i>=0;i--){
  if(n+bound[i]<=best)return;
  const v=cand[i];clique(P&g[v],n+1);P^=1n<<BigInt(v);
 }
}
clique((1n<<BigInt(B.length))-1n,1);
if(D.length!==13||B.length!==192||best!==9)throw Error([D.length,B.length,best,visits]);

```
