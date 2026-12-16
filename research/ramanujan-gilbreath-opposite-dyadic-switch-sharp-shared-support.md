# Opposite dyadic repairs share exactly half a switch

The [bitwise nonic reserve](https://github.com/eliottcassidy2000/math/blob/2283d67546bd9157beb98e8cd6f7a15e88268ef6/research/gilbreath-nonic-bitwise-reserve-9406-and-2058.md) reserves two disjoint copies when both signs of a payment are offered. The [one-oriented-bit construction](https://github.com/eliottcassidy2000/math/blob/99d1c30651011807791a32e98c9c3f2ef4b00df1/research/gilbreath-nonic-one-oriented-bit-bank-4546-reserved.md) is cheaper when a shifted binary interval is enough. There is a third regime: genuinely offer either sign, but only one of them will be executed.

Let P(z)=∏_(e∈E)(z^(2^e)−1), |E|=r≥1, with distinct nonnegative e. Offer P and −z^s P from the same base board, s>0. An overlapping slot must have the same executed sign in the two choices so that one common initial state can support them. **The maximum compatible overlap is 2^(r−1), so the minimum union reserve is 3·2^(r−1), not 2^(r+1).** The smallest positive shift giving any compatible overlap is the highest power of two in the first consecutive run of E. That shift attains the maximum overlap.

Example: at grade five and payment 2^12 take E={0,1,2,4,5}. The lags sum to 55, and shift 4 gives a reserve of 48 sites of span 59 for either sign, rather than 64 sites from disjoint copies. Each execution still flips 32 sites. The two opposite switches are alternatives, not successive operations.

## Proof: one carry branch cannot be long and consistent

The coefficient on a supported subset address is its popcount parity up to the same overall sign. This is the finite binary product mechanism in [Allouche and Shallit, §2](https://cs.uwaterloo.ca/~shallit/Papers/ubiq15.pdf), with inactive bits deleted.

For a shift s to have any overlap its least set bit t must be active. Start at bit t and take the maximal contiguous active run there. In units of 2^t its low word has length N=2^ell, where ell is the run length. Let q=s/2^t mod N, so q is odd. The first missing bit above the run must remain zero; the bit of the shift there fixes the carry out of the run to one specific value. Thus only one of the no-carry and carry branches is possible, of lengths N−q and q respectively. For each fixed compatible choice of the other bits **all** indices in that branch give actual overlaps, and compatibility requires the product of the two low Thue–Morse signs to be constant over that branch (the other bits supply a constant multiplier).

A branch of length greater than N/2 cannot have constant sign product. For the no-carry branch this means 0<q<H=N/2. Evaluate the sign product g(i)=T(i)T(i+q) for i=0,…,H−1, inside the no-carry branch, with T(i)=(−1)^popcount(i). As i+q wraps through H exactly q times, and the upper half is the negative of the lower half, ∏g(i)=(−1)^q=−1: the two lower-half sign lists are permutations of one another and their products cancel. Since H is even (the strict inequality forces N≥4), a constant g would have product +1. For the carry branch use symmetry in the two compared indices to reduce to the no-carry check with displacement N−q, still odd. This proves that any compatible overlap is at most half.

Let j be the top exponent in the initial run of E. Any positive shift less than 2^j either starts outside E and has no overlap, or starts in the initial run and is forced into a no-carry branch strictly longer than half. Thus it cannot be compatible and nonempty. Shift 2^j toggles only bit j on all legal comparisons: carrying into the next, missing bit is disallowed. It gives exactly half the positions, with opposite P signs as required. The rank-r Taylor coefficient is ∏2^e; translation does not alter it or the lower vanishings.

## What this buys

If lower oriented digits already cover [a,a+2^d−1], a single shared-sign reserve at the top bit extends coverage to [a−2^d,a+2^(d+1)−1]. That is three adjacent intervals instead of the two obtained with one top orientation. Whether this saves sites overall depends on where the board can place the shared reserve. It is not a bound on unrelated or nonproduct masks, and this note does not replace either full nonic replay.

The old [physical dyadic endpoint bank](https://github.com/eliottcassidy2000/math/blob/70bfdcac6eff440096524c647d9875a3b2d08307/research/gilbreath-dyadic-handoff-physical-dual-endpoint-bank.md) makes the comparable distinction between one logical mark and its physical sites. There two same-value observations must stay distinct because both are read. Here two alternatives can share an address only when they demand the same initial sign. The no-overlap packing density of a quartic unit is a separate invariant, as are all claims about actual prime gaps.

## Exhaustive finite check

```js
for(let mask=1;mask<256;mask++){
 let S=[[0,1]], lags=[];
 for(let i=0;i<8;i++)if((mask>>i)&1){
  const d=1<<i; lags.push(d);
  S=S.flatMap(([j,e])=>[[j,e],[j+d,-e]]);
 }
 const M=new Map(S);let best=0,first=Infinity;
 for(let s=1;s<=mask;s++){
  let count=0,ok=true;
  for(const [j,e] of S)if(M.has(j+s)){
   count++;
   if(M.get(j+s)===e){ok=false;break;}
  }
  if(ok&&count){best=Math.max(best,count);first=Math.min(first,s);}
 }
 let j=lags[0];while(lags.includes(j*2))j*=2;
 if(2*best!==S.length||first!==j)throw [mask,best,first,j];
}
```
