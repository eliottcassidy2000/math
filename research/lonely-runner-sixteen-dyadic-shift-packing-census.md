# Sixteen runners: exact marks in the sixteen-shift packing test

Use fifteen moving runners with positive integer speeds and critical radius 1/16. This work extends the modular few-exception shift used in [Allikvere’s fourteen/fifteen-runner preprint, Lemma 4.6](https://arxiv.org/html/2609.02604v2#S4) and the repo’s [recursive runner metrics](https://github.com/eliottcassidy2000/math/blob/ae42f1c05f95a62efee128b494545f6a6329ef16/07-reflections/lonely-runner-recursive-metrics-s376.md). The older fourteen/fifteen-runner sessions here label the cases by total runners; the present note addresses the next total, sixteen. This is an all-speed theorem for a family of dyadic residue profiles, not a solution of the sixteen-runner case.

## Keep the pair displacement, not just the capacity

Let the anchor speeds be the multiples of 16. Assume that their subproblem admits a time t₀ with all anchor distances at least 1/16. This follows from a lower-runner case whenever there are fewer distinct anchors than fifteen, and is automatic when the anchor set is empty. At the sixteen shifts t₀+j/16 the anchors stay fixed. For any other speed v, the bad shifts are those whose distance at that speed is strictly less than 1/16.

* If v is odd, there are at most two bad shifts, and a two-point bad set is a translate of {0,d}, d≡v⁻¹ mod 16. Use the unoriented type d∈{1,3,5,7}.
* If v₂(v)=e∈{1,2,3}, the bad set is empty or one congruence class mod 2^(4−e); its largest size is 2^e.

Write u_d for the four odd types, U=sum u_d, and c₁,c₂,c₃ for nonunit counts. A safe time exists if U+c₁+2c₂+4c₃<8 by counting. At equality every row must attain maximum size and the bad sets would have to partition the sixteen shifts. Thus whenever the indicated translated pieces **cannot tile Z/16**, a safe time exists for the original speeds, regardless of the anchor time and without assuming independent phases. Conversely an abstract tiling does not assert the corresponding phases occur, nor that the speeds fail the conjecture.

The reason for these shapes is that vj/16 runs around a grid of size 16/gcd(v,16), with repetitions by congruence class. An open arc of length 1/8 sees at most one grid point when the grid has size at most eight; for grid size sixteen it sees at most two consecutive points in cyclic order. Pulling consecutive points back through the unit gives the marked displacement. Endpoint equality remains safe.

## Exact sixteen-site census

There are **878** saturated integer profiles (u₁,u₃,u₅,u₇,c₁,c₂,c₃) with U+c₁+2c₂+4c₃=8. Exactly **312** tile the abstract shift grid, so **566** guarantee a witness. Of those, **230** already have even U, hence are not explained by the simplest parity obstruction (each unit pair crosses parity and all nonunit pieces have even size on their own parity). This is finite and independent of the magnitude of the speeds.

A hand-checkable family shows why the shift-edge labels matter. Take U=2, c₁=c₂=2, c₃=0. The two size-four pieces have to occupy one mod-four residue in each parity, or there is no room for crossing pairs. The two antipodal size-two pieces must also take one from each parity. This leaves an antipodal pair of slots on each shore. Any perfect matching between the two antipodal pairs uses the **same unoriented distance twice**. Thus two odd speeds of *different* inverse-distance types always admit a lonely shift in this family. With equal types the independent-phase packing can tile: for distance 1 take (0,1),(8,9), the two residues 2,3 mod 4, and the two antipodal pairs (4,12),(5,13). Counts or parity alone cannot distinguish these two outcomes. As a concrete speed family take odd speeds 7 and 13, speeds 2,6,4,12, and any nine distinct positive multiples of 16. The nine anchors use the known lower case.

Exact replay below. The lowest uncovered slot must belong to some remaining piece, so each recursive branch tries exactly one possible translated piece containing it. Memoization retains both the unused slot set and the remaining type counts.

```js
const d=[1,3,5,7,8,4,2], weight=[1,1,1,1,1,2,4];
const masks=d.map((s,i)=>[...new Set(Array.from({length:16},(_,a)=>
 i<4?(1<<a)|(1<<((a+s)%16)):
 Array.from({length:16/s},(_,j)=>1<<((a+j*s)%16)).reduce((x,y)=>x|y,0)))]);
const by=Array.from({length:16},(_,a)=>masks.map(L=>L.filter(m=>m&(1<<a))));
const memo=new Map();
function tile(M,c){
 if(!M)return true;
 const key=c.join(",")+":"+M;if(memo.has(key))return memo.get(key);
 const v=31-Math.clz32(M&-M);
 for(let j=0;j<c.length;j++)if(c[j]){
   c[j]--;
   for(const q of by[v][j])if((q&M)===q&&tile(M^q,c)){
     c[j]++;memo.set(key,true);return true;
   }
   c[j]++;
 }
 memo.set(key,false);return false;
}
let C=[], good=0,bad=0,evenBad=0;
function enumerate(i,s){
 if(i===7){if(s===8){if(tile(65535,C))good++;else{
   bad++;if(C.slice(0,4).reduce((a,b)=>a+b,0)%2===0)evenBad++;
 }}return;}
 for(let a=0;s+a*weight[i]<=8;a++){C.push(a);enumerate(i+1,s+a*weight[i]);C.pop();}
}
enumerate(0,0);
if(good!==312||bad!==566||evenBad!==230)throw Error([good,bad,evenBad]);
```

Three useful archive transfers: the [Gilbreath named pairs](https://github.com/eliottcassidy2000/math/blob/b359adf6547fcd965f46b17c36a2b999371576e4/research/gilbreath-two-hit-wheel-split-sharp-rainbow-cycle-span.md) say to retain the edge labels after splitting the shores; the [first-crossing runner archive](https://github.com/eliottcassidy2000/math/blob/ae42f1c05f95a62efee128b494545f6a6329ef16/07-reflections/lonely-runner-endpoint-cycle-formal-s384.md) says to keep boundary points outside open bad arcs; and the [four-vertex read](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) suggests the antipodal two-by-two comparison where the label first changes the answer.
