# Rule 30: rule out a family of sparse-zero center periods

For the true one-cell impulse, the stationary center cannot eventually repeat the word **0 followed by p−1 ones** for p=8 or any p≥10. More generally, it cannot eventually repeat any pattern in which zeros are grouped as single 0's or groups 010, with at least nine consecutive ones between these groups (cyclically). These are exclusions of actual eventual periods, not just a statement about the density of a synthetic strip. They do not exclude period two, the period-nine single-zero candidate, or arbitrary periods.

## Five-column sieve and the left edge

Allow the sixth right bit to be freely chosen at every time. Encode sites 1–5 as s∈{0,…,31}, with site 1 the lowest bit. Each step with center c and boundary e gives
```
F(s,c,e)=(((s<<1)|c) XOR (s|((s>>1)|(e<<4)))) & 31.
```
For a center word w, let T_w send a set of states to the union of possible outputs on reading w. Starting from all 32 states, T_(111111111) gives {2,6,10,14,18,22,26,30}, all with site 1 equal to zero. Further one steps stay within that set (in one more step one candidate is lost and the set stabilizes). Thus the first zero of either group has zero retained bit. Applying T_01 to the displayed set yields {0,4,8,16,20,24,28}, so the second zero of 010 also has zero retained bit.

For the single-zero period p=8, starting at a zero phase, two iterations of T_(0 1^7) shrink the state set to {0,2,6,10,14,16,18,22,26,30}; this is invariant under the same update and has no odd state. The p≥10 family is covered by the nine-one reset. These tests impose no assumptions on the unknown sixth column, so they are necessary for the fixed impulse.

In each listed periodic candidate, the retained mask is therefore eventually identically zero. The [masked left-half inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/550701d6703171fe11dd10df1cb0f21375eafa2f/abstract-concepts/rule30-masked-neighbor-and-stationary-run-deadlines.md) then completes the contradiction. Compare two center windows separated by the purported period and started after all transients. Their center and mask agree forever, hence the two entire starting left half-rows agree. They cannot: the later row has a one at its leftmost site, strictly outside the earlier row. This step uses the actual finite impulse and not merely a local strip.

```js
const F=(s,c,e)=>(((s<<1)|c)^(s|((s>>1)|(e<<4))))&31;
const all=Array.from({length:32},(_,i)=>i);
function T(S,w){
 for(const c of w)S=[...new Set(S.flatMap(s=>[F(s,+c,0),F(s,+c,1)]))].sort((a,b)=>a-b);
 return S;
}
const A=T(all,"1".repeat(9)),B=T(A,"01"),C=T(all,("0"+"1".repeat(7)).repeat(2));
if(A.join()!=="2,6,10,14,18,22,26,30"||B.join()!=="0,4,8,16,20,24,28"||C.join()!=="0,2,6,10,14,16,18,22,26,30")throw Error("states");
if(T(A,"1").some(s=>!A.includes(s))||T(C,"0"+"1".repeat(7)).some(s=>!C.includes(s)))throw Error("not invariant");
```

## Mixed short and long resets

The invariant set C for period eight contains the nine-one reset set A. Hence one gap of at least nine ones, or two successive gaps of exactly seven ones, enters C at a zero phase. Thereafter every gap of exactly seven or at least nine ones preserves C. In particular *any periodic pattern of isolated zeros whose interzero one-runs all have length 7 or ≥9* is excluded, without requiring equal gap lengths. A gap of length eight is the missing case, not an interpolation between the two proofs.
