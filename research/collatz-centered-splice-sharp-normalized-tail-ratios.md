# Centered signed Collatz splices: sharp normalized ratios through thirteen

This extends [Gauss's half-offset splice](https://github.com/eliottcassidy2000/math/blob/69f50b889dbedd3f238c64a27da93278040faa87/research/collatz-long-first-meetings-after-fast-pair-ascent.md). On the signed shortcut rail with increment ε, the fast pair R=110 has center c=−5ε and multiplier 9/8. For a parity word w, write its formal action as (A_w x+εB_w)/2^|w|. Let a primary tail F begin 111. Require another tail G to have the same formal value at c, and strip any leading copies of 110 from G for purposes of measuring its normalized tail cost. This last normalization deliberately excludes putting arbitrary extra fast-pair blocks into the smaller arm for free.

## Exact normalized frontier

No normalized splice with a smaller starting offset exists for a primary tail of length at most eight. The sharp minimum ratios of smaller to larger offsets, when the primary length is at most k, are

    k         9     10     11     12     13
    ratio    1/4   1/4    1/18   1/18   1/81.

The ratios are realized on both signed rails by actual arithmetic progressions, not just rational shadows. Three records are:

    111000000      0101001        1/4
    11100000000    1011000101     1/18
    1110000010000  1110001100111  1/81

The denominator test makes the census exhaustive. The primary word disagrees with the true center parity at index 2 (zero-based). From the first disagreement onward the exact denominator doubles at every step. Thus the center value of a length-k primary tail has exact denominator 2^(k−2). The normalized G has its first disagreement at one of indices 0,1,2: otherwise its first three bits would be 110, contrary to stripping. It cannot have no disagreement, since its endpoint is not an integer. Hence |G|∈{k−2,k−1,k}. Exact center equality and the ratio of the two affine multipliers are now an exhaustive search over that finite band. It also shows why the quarter-scale tail starts even: this is the G word whose first disagreement time has been pushed back to index zero. The 1/18 and 1/81 tails both start odd.

## Realization and genuinely first meetings

For one of the three records let q=4,18,81 respectively. Center equality gives the affine identity F(c+x)=G(c+x/q), which commutes with adding a common R^L ascent. Choose the marked seeds

    n=c+8^L u,   m=c+8^L u/q,

where q divides u, u is sufficiently large, and

    A_F 9^L u ≡ −ε(B_F−5A_F) mod 2^|F|.

The congruence forces v₂(u)=2, hence is compatible with each q (whose 2-part divides 4). The odd factors of q impose independent CRT constraints. Every initial 110 block is legal, since its marked input offset is divisible by eight. At the very end, if G begins even, the final 110 is followed by an extra even and should not be called a fast pair in the strict exit count; its three shortcuts are still legal. On the other records both routes have L genuine fast pairs. Terminal integer divisibility authenticates all earlier parities of each tail, and the center identity makes the two landing integers equal.

In these three cases the two terminal input bits differ. This proves no earlier common value for all sufficiently large u in the progression, without having to classify raw cross-time shadow coincidences. In fact every visited value is affine in u. If an earlier comparison were an affine identity and both arms had equal remaining length, determinism would give the same last input bit. If their remaining lengths differed, the longer arm would pass through the shared terminal value twice for infinitely many u, forcing the same nonempty parity word to fix infinitely many integers. Its multiplier is a nonunit ratio 3^a/2^b, with b>0, so it has at most one fixed point. Consequently each other comparison has at most one exceptional parameter; discard a finite initial segment. This proves a first meeting in the full shortcut graph, not just its odd-entry compression.

For these primary tails the least prefix multiplier is the final one. For L≥25,37,40 respectively, this multiplier times (9/8)^L is already >1. Every nonempty primary prefix therefore has larger leading coefficient than the start. For sufficiently large u the marked larger arm has never dropped, even at the meeting. Its first triple is at the tail, after the entire fast ascent. The classification is bounded-tail and does not say every Collatz residue has a splice.

## Census replay

```js
let W=[[1,0,""]],all=[W],front=[];
for(let t=1;t<=13;t++){
 W=W.flatMap(([a,b,s])=>[[a,b,s+'0'],[3*a,3*b+2**(t-1),s+'1']]);all[t]=W;
}
function center(t,a,b){
 let N=b-5*a,D=2**t;
 while(D>1&&N%2===0){N/=2;D/=2;}
 return N+'/'+D;
}
for(let t=3;t<=13;t++){
 let M=new Map(),best=null;
 for(let u=t-2;u<=t;u++)for(const [a,b,s] of all[u]){
  if(s.startsWith("110"))continue;
  const z=center(u,a,b);
  if(!M.has(z))M.set(z,[]);
  M.get(z).push([u,a,s]);
 }
 for(const [a,b,s] of all[t]){
  if(!s.startsWith("111"))continue;
  for(const [u,c,w] of M.get(center(t,a,b))??[]){
   const q=c*2**(t-u);
   if(a<q&&(!best||a*best[1]<best[0]*q))best=[a,q,s,w];
  }
 }
 front.push(best);
}
if(front.slice(0,6).some(Boolean)||
   front.slice(6).map(([a,q])=>q/a).join()!=="4,4,18,18,81")throw Error("frontier");
```

Archive draws: [Tate thickness versus coefficient primes](https://github.com/eliottcassidy2000/math/commit/861a3a86098bfba6b85fedb22d0408bcf4baff2e) suggests keeping an exact marked local order, here the first violated center bit; [Pollock's local product asymptotic](https://github.com/eliottcassidy2000/math/commit/a2195afef8d952724e9aca95c241e797c17dd0c9) separates local admissibility from actual positive realization, here resolved by the affine guard; [early rooted Burnside fibers](https://github.com/eliottcassidy2000/math/commit/a1e827f618dd6850052af16d097fe3044eed9bb3) suggest quotienting only the action that fixes the mark, here the initial copies of 110 rather than arbitrary words.

## The three records have different periodic table seams

Extend the [half-offset mod-19 seam](https://github.com/eliottcassidy2000/math/blob/d902da1e06afb9dd35bc995545dce4525fb8925d/research/collatz-table-overlap-along-arcs-and-the-mod19-seam.md) to offset ratio 1/q. Use positive table addresses N=4n+ε and M=4m+ε. At aligned fast-pair starts

    N=qM+19(q−1)ε,    M'=(9M+19ε)/8.

Thus d=gcd(N,M) is the odd part of gcd(M,19(q−1)). For q=4, the possible odd factors are 3 and 19; the 3 factor can appear at the initial alignment but drops out after one block, since M'≡2ε mod 3. For q=18 the factors are 17 and 19; mod 17 the recurrence is M'≡−M+13ε, so the 17 factor pulses every second block precisely on the two-phase orbit of zero. For q=81 the factors are 5 and 19; mod 5 the recurrence is M'≡3(M+ε), so the 5 factor pulses every fourth block precisely on the four-phase orbit of zero. The 19 factor is persistent once present in all three charts (the action there is multiplication by 13). Every initial residue in these odd registers occurs: after prescribing the dyadic tail guard, the smaller seed's offset varies by a power of two, times 8^L at block zero, which is a unit at 3,5,17,19.

On the common address square, equality of least-residue products is equivalent to ik lying in one of the disjoint bands [j MN/d, j MN/d+M−1], with j≥0 (take n large enough that N>M). The exact number of nonempty bands is

    1 + floor((M−1)^2 d/(MN)).

Every band counted is met in the last row i=M−1: consecutive products there are spaced by M−1, no greater than the band width. For fixed d and large M this count is ceil(d/q) in the three charts (none of the possible d/q are positive integers). In particular, once 19 persists, the 1/18 splice alternates **2 and 18** bands on its pulsing phase; the 1/81 splice has a single literal band except for the fourth-step pulse, where it has **2**. These extra shared products do not identify the two orbit vertices or move their first meeting.
