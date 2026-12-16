# Exactly three adaptive or four fixed reports recover a full Sudoku stack

This is the full-color counterpart to the [two-read named-fault result](https://github.com/eliottcassidy2000/math/blob/7ebc29b818b377e7fbfe8b2b3f6d2aeafe3736c5/research/sudoku-tiling-two-reports-full-defect-stack.md). Under the mod-9 shadow and legal row/box premises, the target is the high-digit multiplicity data of all three columns of one stack, not individual cell placements. Each of its three residue fibers is `000` (all clean) or a permutation of the three triple marks `1,2,3`. This gives 343 possible fine states, all realizable by the disjoint stack edits in the previous result. The 20-valued query names a column and independently chooses the complement partner in each of its three fibers, in the [same gauge model](https://github.com/eliottcassidy2000/math/blob/887772c5c2bf4aa0fbec0690facd1b22cc746c71/research/sudoku-tiling-reports-six-ten-twelve-sharp-stack-budgets.md). Within each fiber the chosen partner becomes 11, and the order of the other two names does not affect the collision partition: changing it is a fixed orbit-label permutation commuting with complement and the stipulated reflections.

**Exact budgets, no wrong replies:** three adaptive reports, four fixed reports. The largest first-query fiber is 32 for every choice of column and gauge, so a second query with at most 20 outcomes cannot decode it. All 85,320 fixed triples of distinct queries have at most 316 different outcomes on the 343 possible stacks. Repetitions cannot improve this. The example triple (0,30,70) attains 316. The four fixed queries (0,1,42,79) separate all states. In adaptive mode, first take query 0, choose the second query by the table below, then take the first query injective on the remaining possibilities (or stop at a singleton). Each such third query exists, as the proof certificate checks. No extra precision or numerical heuristic is used.

    first reply:   0  1  3  4  5  6  7 12 13 15 16 17 19 20 21 22 23 28 29 31
    second query:  1 10  0  4  4  4  3  0  9  0  1 10  1  4  4  4  4  1 10  1

Query numbers are 27c+9(a−1)+3(b−1)+(d−1), where c is the tested column (0-based), and (a,b,d) are the three selected complement partners. The orbit code is the least six-bit representative. This certificate enumerates the **exact finite model**, including all query gauges; it does not search over approximations to a real Sudoku board.

~~~js
const V=[[0,0,0],[1,2,3],[1,3,2],[2,1,3],[2,3,1],[3,1,2],[3,2,1]];
const S=[];
for(const a of V)for(const b of V)for(const c of V)
  S.push(a.map((v,i)=>v+4*b[i]+16*c[i]));
const R=m=>((m&1)<<1)|((m&2)>>1)|((m&4)<<1)|((m&8)>>1)|(m&48);
const q=m=>Math.min(m,m^63,R(m),R(m)^63);
const maps=[];
for(let a=1;a<=3;a++)for(let b=1;b<=3;b++)for(let c=1;c<=3;c++)
  maps.push(Array.from({length:64},(_,m)=>q([a,b,c].reduce((z,k,i)=>{
    const v=(m>>(2*i))&3;
    return z|((v===k?3:v===3?k:v)<<(2*i));
  },0))));
const Q=Array.from({length:81},(_,j)=>S.map(s=>maps[j%27][s[Math.floor(j/27)]]));
const assert=x=>{if(!x)throw Error("failed certificate");};
const U=S.map((_,i)=>i);
function bins(B,j){
  const out=new Map();
  for(const i of B){
    const x=Q[j][i];
    if(!out.has(x))out.set(x,[]);
    out.get(x).push(i);
  }
  return out;
}
for(let j=0;j<81;j++)assert(Math.max(...[...bins(U,j).values()].map(B=>B.length))===32);
const reply=[0,1,3,4,5,6,7,12,13,15,16,17,19,20,21,22,23,28,29,31];
const second=[1,10,0,4,4,4,3,0,9,0,1,10,1,4,4,4,4,1,10,1];
for(const [x,B] of bins(U,0)) {
  assert(reply.includes(x));
  for(const C of bins(B,second[reply.indexOf(x)]).values())
    assert(Q.some(v=>new Set(C.map(i=>v[i])).size===C.length));
}
let mx=0;
for(let a=0;a<81;a++)for(let b=a+1;b<81;b++)for(let c=b+1;c<81;c++)
  mx=Math.max(mx,new Set(U.map(i=>(Q[a][i]*64+Q[b][i])*64+Q[c][i])).size);
assert(mx===316);
assert(new Set(U.map(i=>[0,1,42,79].map(j=>Q[j][i]).join())).size===343);
~~~

Three reads with one common gauge, in contrast, have just 169 outcomes. Variable gauges are the extra resource, and feedback is useful even though every probe is one of the same 81 physical options. These are full one-column reports, not pooled mod-27 trits or a result on Sudoku solver runtime.
