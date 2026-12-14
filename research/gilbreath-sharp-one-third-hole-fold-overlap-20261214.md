# A sharp one-third hole threshold for one-step fold mixing

**Proved:** a sharp one-step threshold, and a stronger sufficient hole tolerance for the existing iid reset limit. This extends [Parmenides's quarter-hole contraction](https://github.com/eliottcassidy2000/abstract-structures/blob/12cef03eb9e8bb615e7455d5d892aed8d57196e2/abstract-concepts/gilbreath-quarter-hole-universality-two-step-contraction.md), Shannon's conditional mixing argument, and [Riemann's joint limit](https://github.com/eliottcassidy2000/math/commit/2cf06af6077c8e2caacc427b23086f7aeb7af62e). It is not a model assumption or theorem about prime-gap drivers.

## Exact support obstruction

Let X,Y be distinct integer centers in [0,C], write d=Y−X>0 and s=X+Y, and let E be the permitted drivers in [0,C]. The two one-fold image sets |X−E| and |Y−E| are disjoint iff E has neither a pair at difference d nor a pair at sum s (the latter includes a possible repeated entry). Indeed the absolute values agree iff the two drivers differ by d in one order or add to s. Thus E is independent in the conflict graph with translation edges and reflection edges; reflection-fixed sites are forbidden.

The largest bank allowing any disjoint pair has exactly floor(2(C+1)/3) sites, except when C≡5 mod 6, when it has one fewer. The proof is constructive. Translation edges form residue chains mod d. A chain of length at least two has independence number ceil(length/2), at most two thirds of its length, with equality only at length three. If singleton chains occur then d>(C+1)/2, all others have length two, and a singleton e satisfies C−d<e<d. Its reflection s−e lies in the cap because d≤s≤2C−d. Pair singleton mirrors or delete a fixed singleton from the independent set. Attach any other singleton to its partner in its length-two chain: that yields a path of length three or four in vertices, still with independence ratio at most two thirds. This partition bounds every bank.

For sharpness, use X=0, E=[k,C], k=ceil((C+2)/3), and choose Y at the nearest integer to (k+C)/2. Then |Y−E| lies below k. This attains the bound unless C=3m+2. In that case put D=m+1, C=3D−1. If D is odd, take E=[0,D−1]∪[2D,3D−1], gap d=D and sum s=2D−1; valid integer centers give the full bound. If D is even the bound cannot be achieved. Equality in the partition would require every part to be a three-vertex path. With no singleton, all translation chains would have length three, so d=D; E would be the chain endpoints, whose possible sums miss only 2D−1 and 4D−1 in [0,2C]. Both are odd while s≡d mod 2. With singletons, equality forces one singleton attached to every length-two chain. Then d=2D, and the middle band [D,2D−1] of singletons would have to reflect disjointly from itself, impossible for 2D≤s≤4D−2. The interval construction is therefore sharp also in this case.

If the two image rows share J output heights, remove from E all drivers on the smaller preimage side for each shared output. At most 2J deletions suffice (each side has at most two drivers), and no deletion makes a new collision. Therefore

    J ≥ (|E|−floor(2(C+1)/3))/2.

If every permitted driver has mass at least α/(C+1), the two probability rows overlap by at least αJ/(C+1). With at most (1/3−η)(C+1) holes this yields a uniform Dobrushin contraction with overlap ≥αη/2. The one-third constant is sharp for **one-step overlap**; it need not be the limit for multistep mixing or for the reset law.

## Transfer to the reset law under fewer than one-third holes

Assume fresh iid draws with p_e≤β/(C+1) everywhere and p_e≥α/(C+1) on E, for fixed α,β,η>0, allowing arbitrary probabilities at the exceptional sites. The mean μ is comparable to C. A legal fixed-width parity register has integer midpoint, so the overlap bound applies. The residual-life stationary weights and their shift estimates in the [rough-bias proof](https://github.com/eliottcassidy2000/abstract-structures/blob/40012b4ebcc1f0bda60eac7c97bc98386a426414/abstract-concepts/gilbreath-random-reset-no-smoothness-needed.md) require no lower bound on individual p_e: the interior adjacent difference is (p_x+p_(x+1))/(2μ) and the absolute weights are O(1/C). Thus the stationary hazard for each fixed legal displacement is 1/(2μ)+O_k(C^−2), and pathwise hazards are O_k(1/C). Geometric center mixing now supplies the fixed-radius jump comparison exactly as there (mixing over a growing time block, with double hazards bounded by the squared block length times O_k(C^−2)).

Here is the needed uniform entrance control, avoiding a pointwise lower bound at a hole. For radius k≤εC, take marked displacements |e−center|≤floor(k/2). They shrink the radius to at most floor(3k/4) on the step-two rail (at k=1 they merge it). Shift the stationary weights by each such displacement and omit illegal centers: each cost is O(k/C²), so for small enough ε each marked stationary hazard remains bounded below by c/C and their sum is ≥c'k/C. From any entrance center a fixed b-step block of the unrestricted point chain makes the expected marked hazard at b+1 at least half of this, since its pointwise maximum is O(k/C). Subtract any earlier virtual shrink in the block: by the conditional upper hazard bound the intersecting probability is O(b(k/C)²). Choosing ε smaller if necessary gives a block success probability ≥c'' k/C while comparing the first shrink with the actual interval. Geometric bands then give expected travel time O(C/K) down to radius K. For wider entrances, use a bounded number of overlapping subintervals of radii ≤εC with shared endpoints and apply the same tape. The sum of their final widths bounds the width of the whole interval; the expected sum of their travel times to radius K divided by the number of pieces is O(C/K), with constants depending only on α,β,η. A fold is at most two-to-one, so first entry from above K is still of order K. This proves the same growing-width single-rail limit on scale 2μ. The existing stopped width-two argument applies to the full bank, giving the same independent rate-two exponential factor in the two-rail limit. In particular arbitrarily placed holes of density 30% are allowed. We make no assertion for half-density residue bottlenecks or for dependent forcing.

## Three remote archive reads

- [Signed Collatz complement ladders](https://github.com/eliottcassidy2000/math/blob/7ec2a727e7d09d5a7e1225b5d7867c872f7b1d03/05-knowledge/results/collatz_complement_ladders_20261007c.md): retain the marked translation step independently of the reflection. Here those two comparisons generate distinct graph edges.
- [Kirchhoff tournament metagraph](https://github.com/eliottcassidy2000/math/blob/7ec2a727e7d09d5a7e1225b5d7867c872f7b1d03/05-knowledge/results/electric_metagraph_20261021_hodge_kirchhoff_determination_consecutive_ports.md): use the local graph wiring to price transport instead of only the size of each port class.
- [Summand-graph mirror pairs](https://github.com/eliottcassidy2000/math/blob/7ec2a727e7d09d5a7e1225b5d7867c872f7b1d03/07-reflections/summand-graph-fermat-zeckendorf.md): the corrected setup makes the fixed sum an explicit pairing. Here repeated operands are deliberately included as a forbidden reflection loop rather than discarded.

## Exact replay

```js
const need=(b,m)=>{if(!b)throw Error(JSON.stringify(m))}; let cnt=0;
for(let C=1;C<=17;C++){let B=0;
 for(let x=0;x<C;x++)for(let y=x+1;y<=C;y++){
  const d=y-x,s=x+y,N=C+1, J=1<<N;
  const busy=Array.from({length:N},(_,i)=>((i+d<N?1<<(i+d):0)|(i>=d?1<<(i-d):0)|(s-i>=0&&s-i<N?1<<(s-i):0))); 
  let best=0;
  function maxind(A,k){if(!A){best=Math.max(best,k);return;}let b=A&-A,i=Math.log2(b),v=A^b; if(!(busy[i]&b))maxind(v&~busy[i],k+1);maxind(v,k);}
  maxind(J-1,0); B=Math.max(B,best); cnt++;
 }
 need(B===Math.floor(2*(C+1)/3)-(C%6===5?1:0),[C,B]);
}
console.log({cnt});
```
