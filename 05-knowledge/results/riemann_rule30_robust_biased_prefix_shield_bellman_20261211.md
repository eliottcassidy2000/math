# Rule 30 prefix shields survive a bounded bias

Extend [Euclid's matrix-free fair-input shield](https://github.com/eliottcassidy2000/math/blob/39b94444a4aafb33f9c8fa20fe08d7db7b2d7d31/05-knowledge/results/euclid_rule30_matrix_free_prefix_shield_below_two_fifths_20261211.md). Keep the deterministic twelve-layer certified boundary map and replace its fair expectation by an exact upper envelope over bounded conditional bias. In particular, the retreat is at most **0.420392** per layer for Bernoulli input with bias in [0.48,0.52], and at most **0.451672** on [0.45,0.55]. Both protect a fixed initial prefix simultaneously against every change to its unread right suffix, almost surely in asymptotic limsup.

The same speed bounds hold for any initial binary law whose conditional probability of a one, given all original coordinates strictly to its right, lies in the indicated interval almost surely. Stationarity is needed only for the expected adaptive query statement: for a stationary law in [0.48,0.52], the resulting zero-error forward reader needs at most n+1.420392T+O(1) reads in expectation for n≥2T. These are upper bounds for this shield, not damage-speed equalities or results for a single fixed seed.

## The old suffix is still sufficient for a robust bound

Use q fixed layers at a time. The capped block retreat D and the next retained suffix s' are exact deterministic functions of the old full word of length L=2q−1. These functions are unchanged by the input distribution. In the fair proof the next fresh output bits have distinct, as yet uninspected original leftmost pivots. Read those fresh bits from right to left. Before a pivot is exposed, conditioning on previous choices, the retained state, and already exposed fresh bits uses only original coordinates strictly to its right. Conditional on all those right coordinates, left permutivity expresses its output as the pivot bit XOR a known bit. Thus the probability of either output is between 1−b and b if the original right-conditional law has that property. Conditioning on a coarser history preserves the same bounds. Importantly this does not assert the fresh suffix is independent, or that its law is determined by the retained suffix.

For a fixed state s and bounded potential H, tabulate the payoff D+H(s') on full old words. The largest possible expected payoff over *arbitrary* sequential binary laws with probabilities in [1−b,b] is given by the recursive merge
```
(x,y) ↦ b max(x,y)+(1−b) min(x,y).
```
At the last revealed bit the formula is linear maximization over its allowed probability; applying this at each node proves the finite Bellman envelope. It is therefore valid even conditioned on the entire earlier inspection history. The tree is ordered right to left, so at each merge adjacent packed integers are paired and share all higher bits. As soon as the lower unknown bits have been removed, its entries give all retained-suffix bounds of that length.

## Integer potential certificate

Represent H in units of 10⁻⁶. Use b=B/1000 and upper-round every merge to the next integer. This preserves an upper bound since the Bellman operation is monotone. Two iterations propose a bounded potential by centering the resulting numbers at the empty state. A final pass certifies the following maxima of robust expected corrected retreat over all 4,095 states. The middle column is in the integer units above and per twelve-layer block.

| original conditional range | corrected reward bound | retreat per layer, rounded up |
|---|---:|---:|
| 0.495–0.505 | 4860031 | 0.405003 |
| 0.490–0.510 | 4921370 | 0.410115 |
| 0.480–0.520 | 5044696 | 0.420392 |
| 0.450–0.550 | 5420059 | 0.451672 |

Summing E[D+H(s')−H(s) | history] telescopes the potential. The deviations from these conditional expectations are bounded martingale differences, so the same speed holds in limsup almost surely by a bounded-difference tail bound. A leftover block of fewer than twelve layers adds O(1). For stationary input the original monotone-prefix argument still applies: the distribution of retreat from any fixed cut is the same, and querying until the accepted endpoint reaches the requested target has expected extra cost equal to the sum of the corresponding retreat tails. The base reads and causal light-cone argument are unchanged.

## Replay

The deterministic truth-table fold is from the matrix-free shield. The only stochastic operation changed is the max-bias fold; it uses exact integer numerators in this replay (all well below the safe-integer bound). A ceiling of division by 1000 is exact here because all intermediate integer sizes make the floating-point spacing much smaller than 1/1000; equality cases are integer quotients. The fair ten-layer control gives 0.4072072 after upper rounding, consistent with its sharper unrounded certificate.

```js
function calc(q,betas,steps=4){
 const L=2*q-1,K=1<<L,states=(1<<q)-1,S=1000000;
 const evo=x=>{for(let i=0;i<q;i++)x^=(x>>>1)|(x>>>2);return x;};
 let t=new Uint8Array(1<<(2*q));for(let w=0;w<t.length;w++)t[w]=evo(w<<1)&1;
 const lev=[];
 for(let l=L;l>=q;l--){const z=new Uint8Array(1<<l);for(let i=0;i<z.length;i++)z[i]=t[i]===t[i+z.length]?t[i]:2;lev[l]=z;t=z;}
 const d=new Uint8Array(K),N=new Uint16Array(K);
 for(let w=0;w<K;w++){let D=0;for(let j=1;j<=q;j++)if(lev[2*q-j][w>>>(j-1)]===2){D=q-j+1;break;}d[w]=D;let k=Math.max(0,q-1-D);N[w]=(1<<k)-1+(evo(w)&((1<<k)-1));}
 const X=new Int32Array(K);
 return betas.map(B=>{
  let H=new Int32Array(states),Y=new Int32Array(states);
  for(let pass=0;pass<=steps;pass++){
   for(let w=0;w<K;w++)X[w]=d[w]*S+H[N[w]];
   for(let k=L-1;k>=0;k--){for(let i=0;i<(1<<k);i++){let a=X[2*i],b=X[2*i+1];X[i]=Math.ceil((B*Math.max(a,b)+(1000-B)*Math.min(a,b))/1000);}
    if(k<q)for(let u=0;u<(1<<k);u++)Y[(1<<k)-1+u]=X[u];
   }
   if(pass===steps){let best=-Infinity;for(let i=0;i<states;i++)best=Math.max(best,Y[i]-H[i]);const out={q,B,steps,best,rate:best/(q*S),min:Math.min(...H),max:Math.max(...H)};console.log(out);return out;}
   const c=Y[0];for(let i=0;i<states;i++)H[i]=Y[i]-c;
  }
 });
}
calc(10,[500],4);
calc(12,[505,510,520,550],2);
```
