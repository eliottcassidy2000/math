# Exact forward-only affine quartet relay: 5,897 probes

The unrestricted fixed-chart optimum is already [Kaczynski's 5,896-bank](https://github.com/eliottcassidy2000/math/commit/4154ee88cd03adbfda9ed9115a6dd98769806aeb), using a simultaneous Boolean obstruction. Here is a different, branch-free read: it costs precisely **one extra probe**, with 42 sequential local checks, and one extra is necessary for this forward-only architecture.

Start with the [44-per-line chart](https://github.com/eliottcassidy2000/math/commit/c2a654931368cded898b75f3f630ec4c92cbcef0) on each of the 132 affine lines in F_11². The 5,808 local reads imply that for any pair of candidate orders with the same reports, all comparison differences within each line equal a single binary flip. Lines of different directions that meet may tie their flips with one rooted quartet comparison (choose one nonintersection endpoint on each line). The remaining ambiguity sought is at most global reversal.

A forward proof has one directly tied seed of lines whose common flip is not otherwise fixed. Every later step ties three new nonconcurrent signal lines with two additional probes, and forces their common flip to agree with the seed using a 3-sun whose six nonsignal pairs lie on already certified lines. Directly tying any leftover line costs one probe. The requirement that all opposite-color guard pairs are already certified is what makes this certificate branch-free; it is not a condition on general static sensor banks.

On a nonconcurrent triangle of lines, use the three corners and one interior point on each side. The signal edges form a 3-sun (a triangle with three pendant ears that are each adjacent to a pair of consecutive corners). Its complement is a net: a triangle with one leaf at each vertex. The net admits no transitive orientation: each attaching leaf forces its core vertex to be a source or a sink on both core edges, which is impossible for three vertices. A permutation graph and its complement both admit transitive orientations. Hence the signal flip must agree with the known guard flip.

## Exactly 89 cross-line probes in this architecture

Any first forward step needs at least four **distinct physical guard lines**. The three pendant edges of the net are on distinct lines: a common line would join two corners and contain their opposite-side ears, impossible on a nondegenerate triangle. None of these three lines can coincide with any ear-pair line. If the ear pair contains the pendant's ear, coincidence would put the pendant's corner on a line through that ear and another ear on a side through the corner; this realizes that side line, which cannot also contain the opposite ear. If the ear pair excludes the pendant's ear, coincidence would make all three ears collinear with the pendant's corner, again forcing both sides incident to that corner to coincide. Thus there are three separate pendant lines plus either one or three ear-pair lines. The count is exactly four or six.

With a tied seed of s lines and t successful triple steps, the cross-line probe count is at least

    (s−1) + 2t + (132−s−3t) = 131−t.

Since s≥4 for any nonempty forward run, t≤floor((132−4)/3)=42. A zero-step forward run is no cheaper. The concrete replay uses six seed lines, tied by five probes; then 42 triples use 84 additional probes and certify every line. Hence 5,808+89=5,897 is sharp here.

## Literal certificate

Points have label x+11y. Line t+11s represents y=sx+t for s=0,...,10 and x=t for s=11. Each step lists P,Q,R, and the ears on PQ,QR,RP in that order. The replay only checks the given coordinates; it performs no SAT, search, or permutation enumeration.

```js
const anchors=[2,12,13,16,26,28];
const witness=[[66,28,44,9,106,22],[38,20,119,47,9,28],[112,59,84,44,20,71],[4,61,95,11,99,44],[34,62,97,31,27,28],[13,107,45,4,115,95],[105,10,116,66,14,83],[112,63,91,27,78,70],[99,113,106,37,88,107],[119,25,43,99,107,105],[77,114,100,51,38,25],[22,117,52,59,23,71],[17,67,95,77,22,33],[72,75,113,67,109,18],[112,82,55,11,47,23],[15,71,34,24,29,30],[103,19,75,66,55,77],[31,73,50,78,4,69],[40,118,30,56,74,10],[68,41,57,115,6,79],[81,86,44,77,13,118],[23,58,0,66,79,109],[84,94,8,23,102,11],[53,35,18,67,108,77],[76,98,88,10,92,13],[39,111,79,77,47,59],[58,26,62,33,99,60],[57,102,113,88,14,95],[87,46,20,66,88,22],[40,2,95,11,110,62],[0,52,28,67,77,90],[75,110,78,35,46,2],[6,48,114,11,26,88],[42,109,37,111,13,33],[83,36,2,110,55,22],[91,4,8,110,1,44],[45,15,20,35,11,33],[12,1,24,23,99,0],[91,71,16,0,5,22],[30,44,46,12,45,11],[5,78,26,66,55,110],[120,116,68,110,44,55]];
const q=11,mod=x=>(x+1210)%11,P=(x,y)=>mod(x)+q*mod(y);
const all=Array.from({length:132},(_,i)=>Array.from({length:11},(_,x)=>i>=121?P(i%q,x):P(x,Math.floor(i/q)*x+i%q)));
const K=Array.from({length:121},()=>Array(121).fill(-1));
for(let d=0;d<132;d++)for(const a of all[d])for(const b of all[d])if(a!==b)K[a][b]=d;
const near=(a,b)=>all[a].some(x=>all[b].includes(x));
const component=new Set([anchors[0]]);
while(anchors.some(a=>!component.has(a))){
 const old=component.size;
 for(const a of anchors)if([...component].some(b=>near(a,b)))component.add(a);
 if(component.size===old)throw Error("disconnected seed");
}
const known=new Set(anchors), hist={};
for(const [p,q,r,x,y,z] of witness){
 if(new Set([p,q,r,x,y,z]).size!==6)throw Error("repeated point");
 const a=K[p][q],b=K[q][r],c=K[r][p];
 if(new Set([a,b,c]).size!==3||[a,b,c].some(l=>known.has(l)))throw Error("not a new triangle");
 if(K[p][x]!==a||K[q][x]!==a||K[q][y]!==b||K[r][y]!==b||K[r][z]!==c||K[p][z]!==c)throw Error("ear incidence");
 const guard=[K[p][y],K[q][z],K[r][x],K[x][y],K[y][z],K[z][x]];
 if(guard.some(l=>!known.has(l)))throw Error("guard not yet certified");
 const n=new Set(guard).size; hist[n]=(hist[n]||0)+1;
 for(const l of [a,b,c])known.add(l);
}
if(known.size!==132||witness.length!==42)throw Error("not all lines");
console.log({lines:known.size,steps:witness.length,guardCounts:hist,probes:132*44+anchors.length-1+2*witness.length});
```
