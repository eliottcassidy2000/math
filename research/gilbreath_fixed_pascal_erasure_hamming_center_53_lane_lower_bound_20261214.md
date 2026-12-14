# Fixed Pascal insurance has a Hamming-center obstruction

The [common star basis](https://github.com/eliottcassidy2000/math/blob/db0df0d7aaf54137435bf473741c5e154e46d55c/research/gilbreath_pascal_fixed_single_erasure_insurance_51_lane_barrier_20261214.md) gave 51 total raw lanes as a lower bound for fixed single-loss insurance keeping the calibrated 35. The same basis yields a stronger minimax statement for **two** losses: at least 53 total lanes are needed while retaining that layout. The [verified 68-lane two-loss layout](https://github.com/eliottcassidy2000/math/blob/e06d572ca0a41b365e7d31dd4e0ae72922f329e9/research/gilbreath_pascal_two_erasure_68_lanes_and_tree_damage_20261214.md) retains all 35, so the nested two-loss bracket is 53–68. This is stronger than a bound from looking only at the simultaneous loss of 40 and 248.

## Center law

Start with a saturated meet-closed read Q covering all output coordinates. All its buckets are initially odd. Read r distinct fresh lanes in a fixed plan. Within each bucket choose a representative and use pairs with that representative as a basis of its even motions. Choose r such pivots whose fresh-read images are independent. Let U be the set of old buckets contributing an odd number of selected pivots.

Let E be any inverse-zeta erasure mask: flip any collection of at most e erased raw values, keep the surviving old raw values fixed, and let E record the buckets now even. Thus the unrefined minimum is |Q|−|E|. In bucket j with t_j selected pivots, the cost above that old minimum is at most t_j+(t_j mod 2) if j∈E and t_j−(t_j mod 2) otherwise, by counting changed representative and nonrepresentatives. The common r-pivot basis can attain every required fresh syndrome (the raw reads are independent). Hence there is a completion after that loss of weight at most
```
|Q|−|E| + r + 2|U ∩ E|−|U| = |Q| + r − |E XOR U|.
```
Consequently fixed protection of |Q| paid outputs requires **d(E,U)≤r for every allowed erasure mask E**. The same U must work for all chosen erasures, not just the actual one. Also |U|≤r and |U|≡r mod2. In particular r must be at least the binary Hamming radius of the erasure mask family. A center by itself is only a necessary condition: it need not arise from a common pivot basis for a legal query layout.

## Four two-loss scenarios certify radius ≥18

At prime 84,047 take these four inverse-zeta masks of the original 35 lanes, using flips at both listed erased lanes:
```
{40,186}, {56,248}, {40,56}, {186,248}.
```
At **every one of the 35 bucket coordinates**, exactly two of these four masks are 1. Their summed Hamming distance to any putative center is therefore 70, independent of the center. At least one distance is at least 18. This proves that 17 new lanes cannot insure the original 35 against two possible losses, hence the 53-lane lower bound.

In fact the **center relaxation is sharp**: the center supported on bucket marks
```
56,57,106,122,170,186,248,251,252,255,296,505,506,511
```
is within distance 18 of all 631 masks from 0, 1, or 2 flips. Its distances to the four displayed masks are (18,18,18,16), and its size 14 has the required parity. For one loss, the two disjoint 16-flip masks force radius at least 16; the center (58,122,184,251,254,312,505,510) attains 16. Thus the relaxation gives exact lower-bound radii (16,18) for one and two losses, without implying sufficiency for raw-read insurance.

## Replay
```js
const Q=[40,41,42,56,57,58,104,106,120,122,168,170,184,185,186,187,248,249,250,251,252,253,254,255,296,312,313,504,505,506,507,508,509,510,511],n=Q.length,row=[],C=Array(n).fill(0n);
for(let i=0;i<n;i++){
 let z=1n<<BigInt(i);
 for(let j=0;j<i;j++)if((Q[i]&Q[j])===Q[j])z^=row[j];
 row.push(z);
 for(let j=0;j<=i;j++)if(z>>BigInt(j)&1n)C[j]|=1n<<BigInt(i);
}
const mask=L=>L.reduce((m,a)=>m^C[Q.indexOf(a)],0n);
const center=L=>L.reduce((m,a)=>m|(1n<<BigInt(Q.indexOf(a))),0n);
const pc=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
const four=[[40,186],[56,248],[40,56],[186,248]].map(mask);
for(let i=0;i<n;i++)if(four.reduce((s,v)=>s+Number(v>>BigInt(i)&1n),0)!==2)
 throw Error("unbalanced");
const e1=[0n,...C],e2=e1.slice();
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e2.push(C[i]^C[j]);
const c1=center([58,122,184,251,254,312,505,510]);
const c2=center([56,57,106,122,170,186,248,251,252,255,296,505,506,511]);
if(e2.length!==631||pc(mask([40,248]))!==32||
 Math.max(...e1.map(x=>pc(x^c1)))!==16||Math.max(...e2.map(x=>pc(x^c2)))!==18||
 four.map(x=>pc(x^c2)).join()!=="18,18,18,16")throw Error("centers");
```
