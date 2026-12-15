# A cap verdict needs one selective bit to compose on the actual mixed collar

Extend the [width-17 real collar](https://github.com/eliottcassidy2000/math/blob/2e671ad9c49b4373452c9c40ec0ccd819e3e953f/research/gilbreath_two_sided_cap_guard_exact_plateau_budget_20261215.md#mixed-collar-counterexample-and-an-exact-two-read-test) two sites to the right. In the same notation (anchor prime 191913031, absolute-difference depth 172) ranks k+43 through k+61 give
```
24,0,2,0,2,4,6,4,4,0,0,0,2,2,2,0,2,0,0
```
Permit each of the eleven entries equal to 0 or 4 to toggle independently between those heights. Keep all other entries exact. These completions are synthetic; the untoggled row is actual.

Write L and R for the two overlapping width-18 apexes, with their overlap of width 17 evaluated on the same marked bits. Their next child is |L−R|. All 2048 assignments give the following table, depending only on the three old toggles at zero-based sites 1,5,7 (a,b,c), in order a+2b+4c:
```
L       10 6 2 2 6 2 6 2
R        2 2 2 2 2 2 2 2
|L−R|    8 4 0 0 4 0 4 0
```
In particular the local cap-four verdicts cannot compose: heights 10 and 6 both breach, but against the same shared-side height 2 only the former produces a breach. There is an exact, lazy repair: test the left cap with c then its selected bit (b if c=0, a if c=1). If it is safe, the child is safe. If c=1, the child is safe regardless. Only at c=0 with b=0 is the third bit a needed. This is the same unresolved split on the only branch where the two admissible heights straddle the new threshold.

The optimal adaptive parity cost for the composed verdict is **three**, not two. Its breach set in the three active bits is the singleton (0,0,0); its indicator has Boolean degree three, or equivalently no affine leaf for a breach can leave one active direction free. The original verdict remains a two-query multiplexer. This is an example of when to keep the third bit, not a claim an arbitrary pair of caps recovers |L−R|.

## Replay
```js
const base=[24,0,2,0,2,4,6,4,4,0,0,0,2,2,2,0,2,0,0];
const I=base.flatMap((v,i)=>v===0||v===4?[i]:[]);
const apex=x=>{while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x[0];};
const left=[10,6,2,2,6,2,6,2], right=2;
for(let m=0;m<2**I.length;m++){
 const x=base.slice();
 I.forEach((i,j)=>{if((m>>j)&1)x[i]=4-x[i];});
 const z=(m&1)|((m>>1)&6);
 if(apex(x.slice(0,-1))!==left[z]||apex(x.slice(1))!==right||
    apex(x)!==Math.abs(left[z]-right))throw Error(m);
}
```
The actual extension is independently regenerated with the same segmented sieve as the earlier collar, taking prime indices k+43−172 through k+61 inclusive before folding 172 times. As in the four-vertex XOR chart, composition needs a marked within-fiber distinction even when the first verdict is identical; here the extra read is conditional rather than a global reconstruction.
