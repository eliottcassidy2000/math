# Right-edge optimal fold banks from prime half-gaps capped at three

This is a restricted exact answer to the prime-gap realization question for [Hardy's first-zero banks](https://github.com/eliottcassidy2000/math/blob/1de334dc7a8e6cba378f44f9938542017d81f277/research/hardy-gilbreath-optimal-first-zero-fold-banks-binary-partitions.md). The drivers must be the successive rightmost entries, from the top down, of the adjacent absolute-difference triangle on the last t **normalized half-gaps**. The raw gaps are 2,4,6; all primes are >3. A bank is optimal if its sum is N, its length is the least possible t=ceil(log2(N+1)), and every launch 1 through N hits zero. Positivity and Hardy's suffix inequalities are imposed on the actual drivers. In this model the attainable N are **exactly 1 through 6**.

First all driver values are at most 3. A mass-optimal bank ends with 1; its penultimate entry is at most 2. Thus for t≥2 its mass is at most 3t−3, but minimum depth demands N≥2^(t−1). The two bounds are incompatible for every t≥5 (start with 16>12 and double the lower bound).

For t≤4 enumerate at most 3^t top words. The lists below give every bank with at least one top word, the entire inverse fiber, and the exclusion from all actual prime starts by reduction mod 3. To check the inverse independently, start from the apex and reconstruct each upper row right-to-left, anchoring it at the required driver; each next value is the previous one plus or minus its prescribed difference. Keep values 0,1,2,3 below the top and 1,2,3 at the top. This yields the same fibers as forward folds.
```
t  bank  top half-gap words           excluded by mod 3
1   1    1                            -
2   11   21                           -
2   21   12,32                        -
3   121  231                          -
3   211  112,132,312,332              112
3   311  223                          223
3   321  213                          -
4   3221 2113                         2113
```
For a fixed top word, the offsets of the primes are 0 and twice its successive partial sums. If they occupy all residues mod 3, every translate has a multiple of 3. In particular the only four-step bank in the integer cap, of mass 8, cannot come from a prime staircase: 2113 gives offsets (0,4,6,8,14). The three-step bank 311 is likewise lost, but its mass 5 survives with 121.

The following are actual consecutive prime blocks, one for each mass 1 through 6 in order:
```
11,13
7,11,13
11,13,17
29,31,37,41
19,23,29,31
67,71,73,79   [drivers 3,2,1: total 6]
```
Mass 7 is already absent in the integer inverse table: its only optimal bank is 321 with the first entry increased to 4, outside the cap.

No raw-gap cap holds globally. No claim is made about primes with a gap above 6, arbitrary drivers not drawn from the right edge, or the full Gilbreath wall.

## Repeated hits by the unit continuation

For the [prescribed unit continuation](https://github.com/eliottcassidy2000/math/blob/ce91f3ca7d84e01ee6f7621055c87d813362edf5/research/gilbreath-repeated-first-zero-fold-banks-exact-cost.md), keep one of the jointly optimal first-hit banks and follow it by 2(q−1) unit drivers. This still means one actual right edge, so raising q by 1 extends its top word **two gaps to the left**; its shorter right suffix stays unchanged. For primes starting above 7, starting from the compatible words in the first table, try the nine possible added two-gap prefixes per surviving word, fold, and discard any word whose prime offsets occupy every class mod 3, 5 or 7. The surviving scan is:
```
q    first bank : possible half-gap words
2    21: 1332,3132,3332; 121: 21231; 211: 33132,13332,31332
3    21: 331332,333132,313332; 211: 3313332,3331332
4    21: 33313332
5    none
```
At q=2,3,4,5 the replay attempts respectively 81,63,45,9 extensions. Since the cap-three first bank used at most three drivers, the q=5 examination covers every possible suffix needed to exclude all larger q. For starting primes 5 and 7, inspect their actual consecutive prime gaps through the first eleven primes in each block; neither realizes q=5. The sieve exclusion for larger starts and suffix inheritance therefore exclude q≥5 for all starts >3 (if the shorter suffix starts above 7, it is covered by the sieve).

At q=4, the consecutive primes 344231, 344237, 344243, 344249, 344251, 344257, 344263, 344269, 344273 witness the unique surviving large-start half-gap pattern. The right edge is (2,1,1,1,1,1,1,1), giving a first-hit cap N=3 and the six unit drivers thereafter. Two and three contacts are realized by the corresponding shorter right suffixes. This verifies the cap and exact maximum for the prescribed right-edge continuation, not a claim about general prime gaps or other repeated-hit protocols.

The replay can be implemented directly as follows:
```js
const edge=s=>{let a=[...s].map(Number), d=[];while(a.length){d.push(a.at(-1));a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}return d.join("");};
const admissible=s=>[3,5,7].every(p=>{let x=0,r=new Set([x]);for(let h of s)r.add(x=(x+2*Number(h))%p);return r.size<p;});
let W={1:["1"],11:["21"],21:["12","32"],121:["231"],211:["132","312","332"],321:["213"]};
for(let q=2;q<=5;q++){
  const V={};
  for(let [b,words] of Object.entries(W))for(let s of words)for(let x of "123")for(let y of "123"){
    const u=x+y+s;
    if(edge(u)===b+"11".repeat(q-1)&&admissible(u))(V[b]??=[]).push(u);
  }
  W=V;
  console.log(q,W);
}
```
