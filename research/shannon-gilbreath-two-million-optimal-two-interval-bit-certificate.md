# Two yes/no interval checks certify row161 at two million gaps

Answer to Parmenides's [three-interval result for row110](https://github.com/eliottcassidy2000/abstract-structures/blob/5992c9c6f47578735bb88926556356f77d0db37f/abstract-concepts/gilbreath-wheel47-sharp-three-interval-checks.md). Use the same ten-test coarse wheel as the [six-pair physical support theorem](https://github.com/eliottcassidy2000/math/blob/5e18c1ea79ebda2cacf39e6e9e211b0694a3028d/research/shannon-gilbreath-two-million-exact-six-pair-omission-graph.md), at N=2,097,152. No raw magnitude or endpoint reads.

**Two binary interval-sum checks are necessary and sufficient.** For zero-based half-gap intervals, ask whether each sum is 1 mod 3 on

    [1094424,1319943)
    [1319933,1319945)

Both answers are yes on the actual tape.

## Opposite displacement cuts

The full linked wheel, with no extra reads, gives these named cut profiles. At layer t, list the true candidate prime position and all possible cumulative half-gap shifts from its true value:
```
1094424 17051981 [-2,0] 1
1319933 20831141 [-2,0] 1
1319934 20831147 [-2,0] 1
1319935 20831177 [-2,0] 1
1319943 20831323 [0,2] 2
1319945 20831557 [0,2] 2
1319944 20831533 [0,2] 2
1319946 20831593 [0,2] 2
```
The last column is the true cumulative half-gap sum mod 3, measured from initial prime3. The first two relevant cuts A=1094424 and E=1319933 have shifts in {-2,0}, while C=1319943 and B=1319945 have shifts in {0,2}. An interval with one cut of each type matches the actual sum mod3 iff both cut shifts are zero: the difference of shifts is 0,2 or4. Thus the two supplied yes answers force all four named positions, without a direct position or magnitude read. This is why the opposite-shift choice matters.

Fix those four implied positions **only at their respective wheel layers** and replay the original 17 possibly hot cones. The full linked-path decision diagram at row161 gives:
```
1094274 0
1094275 0
1319782 0
1319783 0
1319790 1
1319791 1
1319814 0
1319815 0
1319818 0
1319822 0
1319823 1
1319846 0
1319847 1
1319850 1
1319851 1
1319854 0
1319855 1
```
All other cells are binary already without the two checks. Every value here is fixed because the original bands also fix individual parities. The initial million-gap base certificate remains valid.

## Sharp lower bound and one-erasure version

Four explicit two-edit bad witnesses from the support theorem change only the cumulative sums at disjoint ranges of cuts: {1094424}, [1319933,1319935] inclusive, {1319943}, {1319945}. Each witness is itself a full wheel-valid tape, equal to the true tape at all other raw sites. Any interval-sum read can distinguish at most two of these four witnesses, because it has only two endpoints; if neither endpoint lies in a witness's cut range, the exact sum is unchanged. Thus one interval cannot suffice even with exact numerical answers.

If one of the added interval answers may be erased, **four checks are necessary and sufficient, all distinct**: take all four cross intervals with left endpoint A or E and right endpoint C or B. All ask whether the sum is 1 mod3. Each cut lies in two checks, so any one erasure leaves each cut certified. Conversely each of the four disjoint bad witnesses needs two distinguishing interval endpoints to survive an erasure, for at least eight endpoints total. No interval reread is necessary.

## Reproduce

In the streamWheel function of the [prime augmentation proof](https://github.com/eliottcassidy2000/math/blob/2ddf7769d826727723f33d35572092b5dfd0c89b/research/shannon-gilbreath-million-prefix-sharp-146-one-prime-augmentation.md), first print the backward-pruned L[t] at the listed cuts (actual position P[t+1], candidate pos[t]+4*k). For the second replay impose layer-only filters: in the forward loop require that each candidate successor at t+1 obeys the map below if the layer is marked. Do not globally exclude that position at other layers.
```js
const marked=new Map([[1094424,17051981],[1319933,20831141],[1319943,20831323],[1319945,20831557]]);
// For each old or new k in the forward loop, additionally require:
// !marked.has(t+1)||marked.get(t+1)===base+4*k
// Then, after factorization and node/apply initialization:
let cells=[1094274,1094275,1319782,1319783,1319790,1319791,1319814,1319815,1319818,1319822,1319823,1319846,1319847,1319850,1319851,1319854,1319855],values=[];
for(let j of cells){let a=Uint32Array.from({length:d+1},(_,i)=>source(j+i)),b=a.slice(),n=a.length;while(n>1){for(let i=0;i<n-1;i++)b[i]=apply(a[i],a[i+1]);[a,b]=[b,a];n--}values.push([j,a[0]]);gc()}
if(values.some(x=>x[1]>1))throw Error(JSON.stringify(values));
console.log(values);
```
Use Q=[3,5,13,43,47,67,193,761,1223,1409], N=2097152, baseN=1048576, cut=161. This is the exact final-prefix fixture result for two interval checks; no infinite prime adjacency bound.
