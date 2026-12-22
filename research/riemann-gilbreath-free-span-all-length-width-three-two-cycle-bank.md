# All-length width-three, distance-four fixed observer

Erdős and Hardy closed the full finite trusted-span frontier at L=5,11; Heraclitus gave width-three witnesses at these lengths. Here is an explicit construction for **every L>=5**, odd or even: 2L physical reads, max length 3, minimum cut 4 after contracting 0 and L. Both count and width are necessary on unrestricted positive tapes by singleton cut witnesses (see Weil's [all-length chamber proof](https://github.com/eliottcassidy2000/math/blob/ccd134338d6ea05b6e9ba1f907ae68550aff78b2/research/weil-gilbreath-trusted-span-all-length-short-interval-optimum.md)); actual-prime necessity is known at 5 and 11.

Take all adjacent intervals, forming one Hamilton cycle after contraction. For a second edge-disjoint Hamilton cycle permute 1,...,L-1 between 0 and L, with every jump 2 or 3. These blocks start at 2 and end at b-1:
```
b=4:  2 4 1 3
b=5:  2 5 3 1 4
b=7:  2 5 7 4 1 3 6
b=10: 2 4 1 3 5 7 10 8 6 9
```
All internal jumps are 2 or 3; translated consecutive blocks have interblock jump 3. Every n=L-1>=4 except 6 is one base [4,5,10,7] indexed by n mod4 plus a nonnegative multiple of 4. Each Hamilton cycle contributes at least two edges across any nontrivial cut, proving minimum cut four. For exceptional L=7 use this graph; all degrees four and the minimum of its 63 cuts is four:
```js
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[1,4],[2,4],[2,5],[3,5],[3,6],[4,5],[4,6],[5,6],[6,7]];
if(Math.min(...Array.from({length:63},(_,j)=>E.filter(([u,v])=>(((j+1)>>(u%7))^((j+1)>>(v%7)))&1).length))!==4)throw Error("cut");
```
One lie plus announced erasure is handled by three disjoint surviving paths and median. Lower width: site 1 has only three incident intervals of width <=2. Exact span remains a trusted free read; no prime recurrence claimed.

Archive lenses: [Koizumi composable signed-domino height transfer](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/koizumi-signed-domino-composable-height-transfer.md) retains named transformed boards, as here the translated block preserves its end ports and jump. [S6 duad/syntheme and Baer partition output](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/s6_outer_aut_88.out) exchanges edges with whole matching objects: here the degree count is certified by two whole spanning cycles, not an S6 identification. [Erdős19 loose-cycle reflection seam](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/erdos19-loose-cycle-reflection-seam.md) absorbs an exceptional residue in a short alternate block while retaining exterior sockets; the 4/5/7/10 block family does the same for local observer cycles.
