# Equal signs stay optimal for separated prime stars

Let p₁<⋯<p_s, s≥5, and let A be the sum of all but the three largest sheets. Suppose the third-largest prime h exceeds A. The [parity-constrained same-sign optimum](https://github.com/eliottcassidy2000/math/blob/8b7c4773787b062b67b5f2e26b9a0bc56d827fa4/research/weil_mixed_prime_separated_star_median_parity_20261214.md) remains the exact optimum among **all sign choices and all integer center weights** for singleton-shift stars. Any genuinely mixed sign pattern is strictly worse, even if its numerator parity is ignored.

This extends the [signed-star histogram and seven-sheet census](https://github.com/eliottcassidy2000/math/blob/9c066f780d7e94440cd3de96360dd44e5159b69a/research/mixed_prime_signed_singleton_stars_exact_denominator_obstruction_20261214.md) in a separated, potentially arbitrarily wide prime bank. It does not address arbitrary cycle trades.

## Rewrite the cost as a saving

Take a random active subset with independent fair bits. Split the shifts into positive and negative classes. Let R₊ and R₋ be their active sum minus active maximum (empty maximum zero); put P=∑p_i. The signed histogram formula gives

```
C(c) = P − E(R₊+R₋) + E|c+R₊−R₋|
     = P + c − 2 E min(R₋,c+R₊).
```

Both identities hold for every integer c, even negative. Let x,y be the active sums of the lower negative and positive shifts, and X,Y their active maxima. The active lower maximum without regard to signs is M=max(X,Y). The same-sign unconstrained saving is A/2−E M/4, by the separated median calculation (its weighted term T/2^(s−1) is E M/4). Its parity penalty is at most 3/2^(s−1)≤3/16. A sharper comparison comes from conditioning on the lower active subsets before pricing the top three. This is the same order-of-aggregation issue as in the atlas [four-box budget card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/box-bounds-and-stable-prefix-cost.md): a relaxed conditional minimizer can bound a joint optimum but need not be simultaneously attainable.

## All three top signs agree

Use global sign to make them negative. In the low half (at most one top active) R₋ is x−X when none is active and x otherwise. In the high half it is at least h. Since R₊≤A₊, the sum of the smaller positive sheets, the signed height R₋−R₊ has a median interval containing [A₋,h−A₊], where A₋ is the lower negative sum. This interval is nonempty because h>A. For c there, min(R₋,c+R₊) equals R₋ on the low half and c+R₊ on the high half. The optimal saving (ignoring parity) is therefore

```
E x − E X/4 + E R₊ = A/2 − E X/4 − E Y.
```

Compared to the same-sign unconstrained optimum, this loses at least 3E Y/4, using M≤X+Y. If any positive shift exists, E Y≥1, since that shift has weight ≥2 and is active half the time. So the loss exceeds the same-sign parity penalty.

## Top signs split two against one

Orient the two top shifts negative. Condition on the lower active subsets and on the active bit of the positive top shift. Over the negative top bits, R₋ takes four equally weighted values x−X, x, x, x+a, where a is the smaller negative top prime. Set t=c+R₊. The conditional maximum of 2E[min(R₋,t)]−t is at its median x, and equals x−X/2. This gives an upper bound even though the actual c must be shared across all conditions. The single positive top contributes R₊=y if active and y−Y otherwise. Averaging, the saving is bounded by

```
E x − E X/2 + E R₊ = A/2 − (E X+E Y)/2.
```

It loses at least E M/4 compared to the same-sign unconstrained saving. The lower set is nonempty and contains a prime ≥2, so E M≥1 and the loss is at least 1/4, again more than the maximum parity penalty 3/16. This proves strict domination in both mixed cases. A literal signed-histogram check below compares all sign masks on 40 separated banks.

```javascript
function allSigns(p) {
 const k=p.length-3,A=p.slice(0,k).reduce((a,b)=>a+b,0),D=2**(p.length-1),N=2*D, P=p.reduce((a,b)=>a+b,0);
 const T=p.slice(0,k).reduce((a,b,i)=>a+b*2**i,0);
 const theory=2*(D*(P-A/2)+T+(p[0]===2?3:0));
 let best=Infinity, signs=[];
 for(let mask=0;mask<D;mask++){
  const H=Array(2*P+1).fill(0);
  let B=0;
  for(let S=0;S<N;S++){
   let a=0,b=0,u=0;
   for(let i=0;i<p.length;i++)if(S>>i&1){
    if(mask>>i&1){u-=p[i];b=p[i];}
    else {u+=p[i];a=p[i];}
   }
   B+=a+b;H[P-u-b+a]++;
  }
  let d=H.reduce((t,n,i)=>t+n*i,0),cum=0;
  for(let i=0;i<H.length;i++){
   const x=N*P/2+B+d;
   if(x%4===2){
    if(x<best){best=x;signs=[];}
    if(x===best&&!signs.includes(mask))signs.push(mask);
   }
   cum+=H[i];d+=2*cum-N;
  }
 }
 if(best!==theory||String(signs)!=='0')throw Error(String(p));
}
const lowBanks=[[2,3],[2,5],[3,5],[3,7],[2,3,5],[2,5,7],[3,5,7],[5,7,11],[2,3,5,7],[3,5,7,11]];
const primes=[7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79];
for(const low of lowBanks){
 const q=primes.filter(p=>p>low.reduce((a,b)=>a+b,0));
 for(let j=0;j<4;j++)allSigns([...low,...q.slice(2*j,2*j+3)]);
}
```

## The first overlap still preserves sign optimality

The same comparison works for 0≤d=A−h≤p₁. At d=0 the [touching-center optimum](https://github.com/eliottcassidy2000/math/blob/b682f2da57ff9000f3b6628da545f221f472e1d3/research/mixed_prime_separated_star_exact_parity_plateau_20261214.md) adds at most 3/D above the separated baseline, with D=2^(s−1). For 1≤d≤p₁ the [first-overlap same-sign formula](https://github.com/eliottcassidy2000/math/blob/99db42f87bc225b9dd16cffd78c96ec1775d4486/research/mixed_prime_star_median_first_overlap_parity_20261214.md) adds (2d+e+δ)/D with e=(A−g)₊ for the second-largest sheet g and δ either 0 or 1, hence at most (3p₁+1)/D.

If all top signs agree but the opposite class is nonempty with largest prime w, its maximum residual is A₊−w. The mixed median interval therefore still contains [A₋,h−A₊+w], because w≥p₁≥d. The mixed loss above the separated baseline remains at least 3E Y/4≥3p₁/8. The split-top bound did not require separation; its loss is at least E M/4≥(p₁+2p₂)/16. Both strictly exceed (3p₁+1)/D, since D≥16 and p₂≥p₁+1. Thus neither touching nor the first overlap can make mixed signs cheaper than the exact same-sign answer.
