# Exact two-fault adjacent Gilbreath reserve certificates

Extend [the adjacent-disagreement formula and one-erasure adjacent comparison DP](https://github.com/eliottcassidy2000/math/blob/9a0475dd76042ac409926083b92773ab5646654e/research/gilbreath-opposite-only-adjacent-certificate-all-fault-budgets.md). Allow both equal and unequal named adjacent XORs within each lane, once per edge. For a known tape, a bank certifies reserve at least k against one wrong report or two known erasures exactly when every below-threshold tape differs from the known report word in at least three positions. For every tape, two interval losses and a single exceptional-interval bit suffice for an exact minimum.

On an interval write each bit as a sign ±1 and S for its signed sum. Its clean reserve is B=(length−|S|)/2. Define A_j to be the maximum reserve loss obtainable by cutting at most j edges of the interval. Flipping a prefix or suffix gives A_1; flipping a contiguous subinterval (or its complement) gives A_2. If P ranges over prefix sums and T over contiguous subinterval sums, both including zero, then A_1=(max |S−2P|−|S|)/2 and A_2=(max |S−2T|−|S|)/2. The extreme prefix and subinterval sums are found in one pass.

A selected bank is a partition into intervals. Its worst two-deletion loss is the larger of (i) the largest A_2 and (ii) the sum of the largest two A_1 values on distinct intervals, padding by zero. This exactly represents arbitrary mismatches: deleting all mismatched reports cuts the relevant intervals, and keeping a compatible completion chooses one sign independently on each remaining component. The minimum possible completed reserve on an original lane equals the sum of component minorities since each component can orient its majority to the same side.

For a guessed loss ceiling e and max single loss h, either h≤floor(e/2), in which case it suffices to enforce all A_1≤floor(e/2), or h>floor(e/2), in which case at most one interval may have A_1>e−h, and it must have A_1≤h. In either case all A_2≤e. Thus run a prefix interval partition DP over clean reserve capped at k+e and one exceptional-interval-use bit. The selected interval costs its length minus one. Concatenate lane states, minimize across e and h. This is exact for any lane count and needs no enumeration of false tapes. The maximum loss never exceeds the global maximum over intervals of max(A_2,2A_1), which bounds the outer loop.

## Two independently recomputed named prime-parity tapes

Use the 16-lane prime tape and k=104 from the cited setup. The underlying odd primes and parity rows were recomputed; these are witness-specific minima, not a uniform bound across the entire prime scan.

| Terminal prime | Last impossible width | First possible width | Reads there | Reads at width 336 |
|---:|---:|---:|---:|---:|
| 21,109,091 | 333 | 334 | 148 | 147 |
| 26,312,717 | 335 | 336 | 147 | 147 |

At the second prime width 336 needs 131 reports for one erasure in the earlier computation but 147 for one lie or two erasures. At that prime width 340 takes 136 reports for the latter budget. On the first tape width 338 already lowers its new budget to 146. None of these inequalities proves the integer cooling step or an infinite prime statement.

### Replay

For convenience these are the recomputed first 340 bits, listed in right-edge depth order, before splitting by depth mod 16:
```
21109091 0110010011110110101111011100110000100001011001100101110101100100010011000110011001111000111000110001100010010000000001101110001010001010111111100000111010100010010001111110001000101011100101010010111111000011000000110110011100001101111101011000011001100111000011000111010100000111101001001100001010000101101000011010000000100011000100101000
26312717 1011111111111111101110011110111011011110100100101111001110011010111100100011100011001011101111101111100011101011110110111111001101101001101100001010111111100000100011011111011011100111100111100100111101101110100101111001010101111011111000100111101111110000110110110011110011011001011100011100110111111000110101001111001010000111100111010110
```
The following reproduces the certified cut prices from a bit-string prefix:
```js
function budget(s,k=104) {
 const S=Array.from({length:16},(_,l)=>[...s].filter((_,i)=>i%16===l))
 .map(u=>u.map((_,i)=>{let a=0,l=0,h=0,n=0,p=0;
 return u.slice(i).map((b,z)=>{a+=2*Number(b)-1;n=Math.min(n,a-h);p=Math.max(p,a-l);
 l=Math.min(l,a);h=Math.max(h,a);let A=Math.abs(a);
 return [i+z+1,z,(z+1-A)/2,(Math.max(Math.abs(a-2*l),Math.abs(a-2*h))-A)/2,
 (Math.max(Math.abs(a-2*n),Math.abs(a-2*p))-A)/2]})}));
 const F=S.map(l=>l[0]?.at(-1)??[0,0,0,0,0]),B=F.reduce((s,v)=>s+v[2],0),
 Q=F.map(v=>v[3]).sort((a,b)=>b-a);
 if(B-Math.max(Q[0]+Q[1],...F.map(v=>v[4]))<k)return null;
 const lim=Math.min(B-k,Math.max(...S.flat(2).map(v=>Math.max(v[4],2*v[3]))));let best=10000;
 for(let e=0;e<=lim;e++)for(let h=Math.floor(e/2);h<=e;h++){
  let K=k+e,N=K+1,dp=new Int16Array(2*N).fill(10000);dp[0]=0;
  for(const l of S){
   const D=Array.from({length:l.length+1},()=>new Int16Array(2*N).fill(10000));D[0]=dp;
   for(let i=0;i<l.length;i++)for(const [j,c,b,L,M] of l[i]){
    if(L>h||M>e)continue;const z=L>Math.min(h,e-h)?1:0;
    for(let r=0;r<=1-z;r++)for(let a=0;a<N;a++){
     const v=D[i][r*N+a]+c,q=(r+z)*N+Math.min(K,b+a);if(v<D[j][q])D[j][q]=v;
    }
   }
   dp=D.at(-1);
  }
  best=Math.min(best,dp[K],dp[2*N-1]);
 }
 return best<10000?best:null;
}
```

## A probabilistic comparison, not a model of consecutive primes

For alternating-run transitions that flip independently with probability q∈(0,1), the disagreement-only width divided by the target k converges almost surely, when f/k→γ, to min((1+γ)(1+q)/q,(2+γ)/q). Indeed geometric run lengths give M/width→q/(1+q) and (M+H)/width→q. Substitute these into the two exact branches of the disagreement-only result. The further condition 2(M−k+1)≥f+1 in the expensive branch is asymptotically weaker than M+H≥(2+γ)k. The crossover is γ=(1−q)/q. With fair independent bits q=1/2, the prefix width switches from slope 3(1+γ) to 2(2+γ) at γ=1. The clean (length, reserve) matchings and adversarial loss need to be compared before attributing the finite locality penalty to the primes themselves.

Structural comparisons: the [square-sum bank](https://github.com/eliottcassidy2000/math/blob/667ba17ace680eb0885d6fe569db801c185c1a99/research/first-25-square-sum-path-one-erasure-bank.md) loses one named measurement rather than a whole block; the [fold-fan calculation](https://github.com/eliottcassidy2000/math/blob/c9221dadca4efb04383df687e270dc9285ab4679/research/gilbreath-depth118-full-fold-fans-at-the-two-first-extremizers.md) keeps actual integer affine segments, not just the sign losses; the [even-wheel width computation](./even-wheel-diameter-half-orbit-two-cut-budget.md) also separates two-site cuts from one grouped symmetry orbit.
