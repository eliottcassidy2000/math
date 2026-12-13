# Gap cap 10: the 7-wheel still supports a persistent Gilbreath strip

Follow the [sharp mod-30 cap-eight certificate](https://github.com/eliottcassidy2000/math/commit/0e1f0539b07acc552c0b5707ba146a677ccb0ee5) and [common comparison signs](https://github.com/eliottcassidy2000/math/commit/1607276d7bd3d5a938d8f38fa3252a8bee9c06e5). Here a wheel-admissible tape is a list of positive even gaps whose consecutive partial-sum labels stay coprime to the wheel; the labels need not be prime. Normalize g=gap/2−1.

**An analytic cap drop.** Any gap-cap-10 tape of prime labels above 3 (even just wheel-admissible modulo 3) has maximum normalized height at most 3 after two differences. Indeed a height-4 output at depth two needs all three top cells in {0,4} (an output at the original maximum forces every ancestor extreme). Their raw gaps are 2 or 10. Such gaps have opposite nonzero residues mod 3 and must alternate: two equal consecutive nonzero gaps would visit the forbidden class. The two outer cells therefore agree, and the depth-two output is zero, a contradiction.

**A different threshold for freezing to binary.** The following block starts at residue 23, accumulates raw displacement 210, and repeats indefinitely without ever leaving the units modulo 210:
   
    3, 4, 0, 4, 3, 4, 3, 4, 3, 2, 1, 2, 3, 4, 3, 4, 3, 2, 1, 2, 3, 4, 3, 4, 0, 4, 0, 4

Its second absolute-difference row already uses only 0 and 3. Its entire height-3 Pascal trace survives forever; on 28 cyclic sites the attractor has exact time period 28 and starts in row 4. Thus adding the 7 constraint to the 30-wheel does not make cap 10 enter the binary sector, even when the comparisons are forced by actual integers. This is stronger than finding a cap-three pattern with independently compatible residue charts: one marked increasing integral tape carries all the prime wheels simultaneously.

Here is a finite certificate, including the first 32 rows. After it repeats, no subsequent row can change its state.

```js
const a=[3,4,0,4,3,4,3,4,3,2,1,2,3,4,3,4,3,2,1,2,3,4,3,4,0,4,0,4], step=u=>u.map((x,i)=>Math.abs(x-u[(i+1)%u.length]));
let p=23,x=a,seen=new Map;
for(const g of a){if([2,3,5,7].some(q=>p%q===0))throw Error("wheel");p+=2*(g+1);}
if(p!==233)throw Error("translation");
for(let t=0;t<=32;t++){
 if(t===2&&!x.every(v=>v===0||v===3))throw Error("shallow strip");
 if(t>=2&&!x.includes(3))throw Error("height not persistent");
 const k=x.join();
 if(t<32&&seen.has(k))throw Error("earlier repeat");
 if(t===32&&seen.get(k)!==4)throw Error("wrong cycle");
 seen.set(k,t);x=step(x);
}
```

To generate the block rather than guess it, take states consisting of the last two normalized gaps and the current residue mod 210. Append each next height 0 through 4, test the new residue and the new depth-two value, and retain only output 0 or 3. A breadth-first return search with two flags (have seen a 0, have seen a 3) supplies a mixed cycle. The proof of permanence above is independent of the search and avoids assuming that every mixed periodic binary tape persists.

At the next wheel, modulo 11, a lap increases every addressed label by 1, so 11 laps necessarily fail. That only kills this constructed orbit, not all growing cap-10 words. For actual primes the unbounded-gap problem and the later-depth strips of the [deterministic criterion](https://arxiv.org/html/2607.08712v1#S1.SS4) remain.
