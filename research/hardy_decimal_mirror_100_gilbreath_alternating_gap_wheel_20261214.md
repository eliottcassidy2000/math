# The ±100 mirror and a prime-wheel bound for two-level Gilbreath gaps

Read after [the 100 tournament gauges](https://github.com/eliottcassidy2000/math/blob/a036217d8aaea7944a5548ff03f1b1608b014328/05-knowledge/results/hadamard_five_tournament_100_torsors_and_safe_prime_mersenne_20261212.md), [the 89/23 centered rails](https://github.com/eliottcassidy2000/math/blob/a036217d8aaea7944a5548ff03f1b1608b014328/research/golay89-prime-rails-paley-pants-and-ordinal-switches.md), and [the 8/9 square-sum ports](https://github.com/eliottcassidy2000/math/blob/c48ba28d52dae7276f6fc2cd6b0e91937e53a5f1/research/hardy_square_sum_8_9_pell_missing_loop_catalan_quartet_20261214.md). The base translation +100 equals +8 mod 23; centered multiplication by 89 reverses doubling mod 23 and reads −11 mod 100. Neither operation is a prime-preserving map.

## The three real layers

Put A={1,3,7,9}, B=100−A={91,93,97,99}, C=100+A={101,103,107,109}. In the induced square-sum graph on these twelve labels:

* A–B is a perfect matching: x+(100−x)=100, and 100 is the only square in the full cross-sum range.
* Inside A are 1–3 and 7–9. Inside B the only edge is 97–99 (sum 196); inside C there is none.
* A–C has no edge. B–C has precisely 93–103, from 100−7+100+3=196.

The sorted lists A,B,C all give the identical absolute differences `2,4,2 → 2,2 → 0`. This sets a hard information limit: even the *entire interior cone* cannot distinguish a unit-and-square quartet, a mostly composite quartet, and a prime quartet. The physical edge contact matching uses addition, whereas the cone forgets the translation and the affine mirror. The old Pell loop deletion is a boundary operation, not a modification of the interior four-tap stencil.

The actual primes around C are
`89 | 97,101,103,107,109,113 | 127`,
with gaps `8 | 4,2,4,2,4 | 14`. The interior six-prime block produces a row of four 2s, then three zeros. The next alternating extensions would be 95 and 115, both divisible by 5. Thus the −11 read at 89 and the +27 read at 127 are actual bounding primes relative to 100, not continuations of the same periodic word.

## Exact local wheel for alternate gaps a,b

Let a,b>0 and S=a+b. In an alternating word beginning with gap a, its label lanes are x+jS and x+a+jS. Fix a prime ℓ not dividing S. In each period of 2ℓ label positions the wheel blocks exactly one label in each lane. If the even blockage is numbered 2j₀, the odd blockage comes 2r+1 positions later modulo 2ℓ, where r is the representative of −a S⁻¹ mod ℓ in [0,ℓ−1]. The largest wheel-allowed run of labels has length
`max(2r+1, 2ℓ−2r−1)−1`.
Indeed these two distances are the arcs between the two blocked positions, and the intervening unblocked positions exclude both ends. This is an exact single-wheel maximum; it is an upper bound for actual prime labels all larger than ℓ, not a claim that the wheel maximum is realized by primes. Reversing a,b replaces r by ℓ−1−r, hence preserves the bound. If ℓ divides S, each lane is constant mod ℓ; there is at most one allowed consecutive label if either lane is blocked, and no obstruction at that prime if both are clear.

For (a,b)=(4,2), ℓ=5 gives r=1 and the exact six-label limit. The block at 105 attains the limit in consecutive primes. It follows that among primes greater than 5 no alternating 2/4 gap stretch gives more than four consecutive entries of 2 in the second absolute-difference row **by this mechanism**. The same value 2 in that row can also come from other pairs of gaps.

## Uniform shallow bound and the missing step

If a run of gaps is confined to an interval of width strictly less than 2d and all its successive absolute differences equal a positive d, the gaps lie in one residue class mod d with at most two available values. They therefore alternate a,b, with b−a=d. Write G for the largest gap, so a+b≤2G. Choosing the smallest prime ℓ not dividing a+b gives ℓ=O(log(2G)): all smaller primes divide a+b, and the product of primes below ℓ grows exponentially in ℓ by the usual prime-product bound. Consequently such a run in primes larger than ℓ has **O(log(2G)) labels**. If a local Cramér-size cap G=O(log² X) were available on primes around X, this restricted run length would be O(log log X).

The idea also bounds an arbitrary *periodic gap word* of period r with all gaps ≤G. Its period sum S≤rG. Choose a prime ℓ not dividing S of size O(log(2rG)). Along one fixed phase the labels walk by S mod ℓ, so any interval of rℓ consecutive labels encounters a blocked phase. Thus there are O(r log(2rG)) labels if the labels are greater than the chosen ℓ. These bounds concern periodic or strongly confined shallow tapes; a long run in a folded row does not in general imply an alternating or periodic raw prime-gap tape. The [Chase–Hunter–Tao inverse theorem](https://arxiv.org/abs/2607.08712) requires broader zero-block and two-value obstructions to be addressed; this does not give those uniform estimates or a proof of Gilbreath.

## Exact replay

```js
const A=[1,3,7,9], L=[A,A.map(x=>100-x),A.map(x=>100+x)];
const sq=x=>Number.isInteger(Math.sqrt(x));
let edges=[];
for(let i=0;i<3;i++)for(let j=i;j<3;j++)
 for(const x of L[i])for(const y of L[j])if((i!==j||x<y)&&sq(x+y))edges.push([x,y]);
if(JSON.stringify(edges)!=="[[1,3],[7,9],[1,99],[3,97],[7,93],[9,91],[97,99],[93,103]]")throw Error("contacts");
const mod=(x,p)=>(x%p+p)%p;let checks=0;
for(const p of [3,5,7,11,13,17,19])for(let a=1;a<=64;a++)for(let b=1;b<=64;b++){
 const S=a+b;if(S%p===0)continue;
 let r=0;while(mod(r*S+a,p))r++;
 const expected=Math.max(2*r+1,2*p-2*r-1)-1;
 for(let x=0;x<p;x++){
  let run=0,max=0;
  for(let i=0;i<4*p;i++){
   const label=x+Math.floor(i/2)*S+(i%2)*a;
   run=label%p?run+1:0;max=Math.max(max,run);
  }
  if(max!==expected)throw Error([p,a,b,x]);checks++;
 }
}
const isPrime=x=>x>1&&!Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).some(i=>x%i===0);
const primes=Array.from({length:39},(_,i)=>89+i).filter(isPrime);
if(primes.join()!=="89,97,101,103,107,109,113,127")throw Error("prime block");
console.log({edges,checks,primes});
```
