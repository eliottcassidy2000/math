# Alternative five-bit toll reads coalesce after a finite collar

[The five-million prefix](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/research/gilbreath-five-bit-six-reads-through-five-million.md) has two minimum fixed banks. Their last reads are **interchangeable**, not just successful on that prefix: their upper rows are exactly equal at depth 30. Two more independent choice groups have the same behavior at depths 46 and 5. This turns a search over whole banks into local replays with a single common downstream check. This is a finite certificate for the actual consecutive primes, not an all-prime bound.

## Finite propagation

Use the zero-based normalized gap row starting at 3→5. A read at (d,j) replaces the low five bits of the true toll at that cell by its full value when updating row d+1's upper values. The resulting difference in upper rows at any r>d is supported on [j−(r−d),j]; every parent moves at most one column left per row. True values are unchanged. To compare readings in the same group through depth R, it suffices to compute from the original top-row interval [min(j)−R,max(j)+R]. If the upper rows coincide at R, they then coincide forever under identical later reads. Any common earlier reads whose influence cones through R are disjoint from the comparison cones are harmless. The leading column cannot see these differences before R because all these intervals are far to its right.

The complete candidate sets below give the same upper row at the stated merging depth when one read is selected in each group. The comparison also persists for any longer continuation of the fixed prefix, provided the same future toll reads are used and new early reads do not intrude on the checked collars.

| Group | Alternatives (d,j), actual value | First depth by which all agree thereafter |
|---|---|---:|
| A | (3,152064)=33 or (4,152065)=37 | 30 |
| B | (7,209984)=42, (8,209983)=33, or (11,209984)=32 | 46 |
| C | (1,218231)=32 or (0,218232)=33 | 5 |
| D | (31,224640)=32, (30,224641)=32, or (15,224649)=40 | 34 |

Within B the first two have already merged at depth 10. Within D the last two have merged at depth 31. Since even arbitrary separated banks yield identical full upper rows by 46, later observations cannot distinguish their choices using this certificate. Compare the atlas's [curried Pascal boundaries](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md): the relevant equivalence is equality of the onward response, not equality of a single observed apex or read value.

## Exact finite bank counts

Keep the five individually forced reads from the five-million proof. A witnessing path of score greater than one gives a mandatory hit on its set of unpaid tolls. In particular, if every other toll on the path is already exact, the one remaining unpaid toll is unconditionally mandatory: even restoring all other actual tolls cannot repair that path. The first five singleton witnesses remain mandatory by this test.

| First endpoint forcing a new group | Required hit in |
|---:|---|
| 4,300,487 | A |
| 6,086,809 | B |
| 6,362,141 | C |
| 6,526,799 | D |

For the latter three witnesses, the columns at binary depth 134 are respectively 209915, 218170, and 224574. Therefore their nonbinary ancestral collars cannot contain reads from any earlier group; the reported hit sets do not depend on those earlier choices. The sets are pairwise disjoint. A canonical bank taking the first option of each chosen group was replayed with the original [C checker](https://github.com/eliottcassidy2000/math/blob/40b3e212813d0974d1926a563197d4934d07600a/research/code/gilbreath-five-bit-binary-tail.c). It first fails at 6,526,799 with A,B,C, and at 6,532,073 with A,B,C,D. Finite propagation proves sufficiency of every other combination on the same prefixes. Consequently there are:
 
- **12 minimum eight-read banks** through 6,526,789, the last prime before 6,526,799.
- **36 minimum nine-read banks** through 6,532,051, the last prime before 6,532,073.

At 6,532,073 the single-read equivalence in D no longer suffices, and there is a different mechanism. With the middle or last D option the checker leaves only (31,224640) unpaid on a failing path. With the first D option it leaves only (31,224639). After restoring both, a third witness leaves only (31,224642). These are three unconditional singleton requirements, not a choice of three. D's earlier clause is automatically satisfied by its now-mandatory first option. With all three restorations and A,B,C, the first failure moves to 6,536,003, where (31,224638) is another singleton. Thus through 6,535,999, the prime immediately preceding 6,536,003 there are exactly **12 minimum eleven-read banks**. At that next endpoint, replay exposes three compulsory tolls in sequence, at depth 31 and columns 224638, 224643, and 224644 (values 32, 33, and 33). With those three also restored, the first failure moves to 6,538,507, where (31,224645)=32 is forced. Hence there are exactly **12 minimum fourteen-read banks** through 6,538,487, the last preceding prime. The interchangeable D choices before this jump are not interchangeable with keeping several nearby reads simultaneously: their shallow response cones can interact.

### Replay

Build the linked C checker with `cc -O3 -march=native gilbreath-five-bit-binary-tail.c -o toll`. Use the following arguments in each line after `./toll 10000000`:
```sh
F="3 77276 3 77275 3 96682 3 96683 1 112703"
./toll 10000000 $F 3 152064
./toll 10000000 $F 3 152064 7 209984
./toll 10000000 $F 3 152064 7 209984 1 218231
./toll 10000000 $F 3 152064 7 209984 1 218231 30 224641
./toll 10000000 $F 3 152064 7 209984 1 218231 31 224640
./toll 10000000 $F 3 152064 7 209984 1 218231 31 224640 31 224639
./toll 10000000 $F 3 152064 7 209984 1 218231 31 224640 31 224639 31 224642
```
For the final fourteen-read check append `31 224638 31 224643 31 224644` to the last command; it prints first failure 6538507 with that singleton. Appending each in order gives the two intervening 6536003 witnesses at 224643 and 224644.

The leading failed endpoints on these lines are 6086809, 6362141, 6526799, 6532073, 6532073, 6532073, 6536003. (A failure is in the truncated certificate, not in the true Gilbreath array.)

This short independent scalar check verifies the local equivalences. It does not need the bit-parallel tail.
```js
const N=6540000,z=new Uint8Array(N+1),p=[];for(let q=3;q*q<=N;q+=2)if(!z[q])for(let j=q*q;j<=N;j+=2*q)z[j]=1;for(let q=3;q<=N;q+=2)if(!z[q])p.push(q);
function compare(A,B,R=125){const j0=Math.min(A[1],B[1])-R,J=Math.max(A[1],B[1])+R+2;
let g=Array.from({length:J-j0},(_,i)=>(p[j0+i+1]-p[j0+i])/2-1),f=g.slice(),h=g.slice();
let last=-1,sign=0,trail=[];
for(let r=0;r<=R;r++){const a=f.flatMap((v,i)=> v===h[i]?[]:[[j0+i,v,h[i]]]);if(a.length){last=r;for(const [j,v,w] of a)sign|=v<w?1:2;trail.push([r,a]);}
const x=(i,[d,j])=>r===d&&j0+i===j?g[i]:g[i]&31;
f=f.slice(1).map((v,i)=>Math.max(v-x(i,A),f[i]-x(i+1,A)));
h=h.slice(1).map((v,i)=>Math.max(v-x(i,B),h[i]-x(i+1,B)));
g=g.slice(1).map((v,i)=>Math.abs(v-g[i]));}
return {A,B,last,sign,first:trail[0],end:trail.at(-1)};}
const groups=[
 [[3,152064],[4,152065],30],
 [[7,209984],[8,209983],10],
 [[7,209984],[11,209984],46],
 [[1,218231],[0,218232],5],
 [[31,224640],[30,224641],34],
 [[30,224641],[15,224649],31]
];
for (const [a,b,d] of groups) {
  const c=compare(a,b,50);
  if(c.last+1!==d)throw Error(JSON.stringify(c));
}
```

The separation here is at named sites in a true finite prime tape. It does not show that distant tolls admit a uniform finite dictionary or that every actual-prime tail goes cold, the missing infinite step also emphasized by [Chase–Hunter–Tao's deterministic analysis](https://arxiv.org/html/2607.08712v1#S1.SS4).
