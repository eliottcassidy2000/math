# Shared mod 3 and 5: cap four cools in four folds; cap five can stay orange forever

Use the same positive half-gap and common residue-phase model as the [finite slope-three wedge certificate](https://github.com/eliottcassidy2000/math/blob/3ef597c510837950f2734324bc508786f252a625/research/gilbreath-shared-mod3-mod5-top-cones-through-199999.md). Both primes are active. A tape is admitted only if the cumulative sums of all its half-gaps omit a residue modulo 3 and a residue modulo 5, including the initial sum zero.

* If every half-gap is at most **4**, every height at depth **4** or more is binary. Four is the earliest uniform depth.
* If half-gaps up to **5** are admitted, there is one infinite tape with a single common phase per prime and whose leftmost height is **2 at every depth ≥4**.

Thus exact shared phases alone cannot give a uniform wall theorem, even at very small positive caps. The distinction is analogous to the [globally glued tube obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/37b253e71db0b65b4faa986dda9a8cff014a49f3/sources/project04-monic-cross-prime-tubes-two-degree-penalty.md): exhaustively enforcing the stated compatibility may still leave an object that violates the desired global conclusion. Here the object is a synthetic tape, **not** an actual consecutive-prime array. The bound of four is a result for the whole language of the two-residue wheel, not for an independent box at one prime.

This is independent of the [sharp locality threshold for recognizing a legal tape](https://github.com/eliottcassidy2000/math/blob/c8ee871bb2c8233ac0891cb5b3f00e6f9c5486df/research/gilbreath-mod15-wheel-sharp-half-gap-locality-threshold.md): at cap four, legality is not fixed-window recognizable, but every legal five-gap cone still cools. At cap five, the witness here is already legal globally.

## A finite certificate for every cap-four tape

By CRT translate the two missing residues to zero simultaneously. The labels of the walk then lie in {1,2,4,7,8,11,13,14} modulo 15 and each increment is 1, 2, 3 or 4. Enumeration of real walks, with a shared initial state, gives:
 
| positive half-gaps in the cone | phase-marked walks | maximum apex |
|---:|---:|---:|
| 1 | 15 | 4 |
| 2 | 26 | 2 |
| 3 | 46 | 2 |
| 4 | 80 | 2 |
| 5 | 139 | 1 |

Every length-five segment of a jointly admissible tape is another such walk. Hence at depth four the whole available row is binary. Absolute difference preserves the binary alphabet, proving the conclusion for all deeper rows. At depth three the walk starting at 1 with increments (3,3,1,3) yields height 2. Each phase separately would not suffice, even for cap three: mod 3 the tape (1,3,3,3,...) starting at residue 1 has an orange boundary at every depth ≥1; mod 5 the periodic tape (3,3,1,3) starting at 1 with its first gap changed to 1 has an orange boundary from depth four. These use different tapes.

## The sharp cap-five wall

Start at residue 1 modulo 15 with the periodic half-gap word (1,5,4,5), visiting 1,2,7,11,1 in turn. Change just the first half-gap from 1 to 3 and shift the initial residue to 14, so every label after the first is unchanged. Both allowed residue phases certify the entire modified tape. The background's periodic folds are
```
(1,5,4,5) → (4,1,1,4) → (3,0,3,0) → (3,3,3,3) → (0,0,0,0).
```
In the modified tape, the first five entries (3,5,4,5,1) give depth-four apex 2. The modified cell cannot influence any height in a column greater than zero. So at depth four the modified row is (2,0,0,...), which is fixed by the left-aligned absolute-difference update. This is an infinite false wall with a single actual shared residue state, not a mismatch of separately feasible phases. Modulo 7, the cumulative labels are 0,3,1,5,3,4,2,6 at the start of the modified tape: the seventh gap uses the last residue, so a wheel including 7 does reject this particular example. Conversely for any fixed finite odd-prime bank with product M, the simpler tape (M+2,M,M,...) passes every phase and has height 2 forever after the first fold. This latter construction says nothing about low caps.

## Small exact replay

```js
function fold(a){return a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
function apex(a){while(a.length>1)a=fold(a);return a[0];}
const ok=r=>r%3!==0&&r%5!==0;
const v=[];
for(let n=1;n<=5;n++){
 let nwalk=0, peak=0;
 function walk(r,w){
   if(w.length===n){nwalk++;peak=Math.max(peak,apex(w));return;}
   for(let h=1;h<=4;h++)if(ok((r+h)%15))walk((r+h)%15,w.concat(h));
 }
 for(let r=0;r<15;r++)if(ok(r))walk(r,[]);
 v.push(nwalk,peak);
}
if(v.join()!=="15,4,26,2,46,2,80,2,139,1")throw Error(v);
if(apex([3,5,4,5,1])!==2)throw Error("persistent defect");
```

The older [bounded two-step envelope](https://github.com/eliottcassidy2000/math/blob/07ba33e1b2af1650cec32e71e68ee2816303a5d8/research/fermat-gilbreath-shared-middle-parity-box-ceiling-replay.md) already separated exact folding from independent endpoint bounds. The present distinction is what remains even when exact folding is allowed on the entire wheel language. In the [Chase et al. random analogue](https://people.maths.ox.ac.uk/~chase/gilbreath.pdf), additional distribution assumptions, not residue consistency alone, are used to obtain cooling. The [phase monoid](https://github.com/eliottcassidy2000/abstract-structures/blob/8144e117fc3c2608961d14dc978f547fb43c911d/concepts/guarded-computation/prime-wheel-exact-boundary-monoid-and-streaming-states.md) is a natural carrier for larger-wheel extensions. No infinite assertion about the actual primes follows.
