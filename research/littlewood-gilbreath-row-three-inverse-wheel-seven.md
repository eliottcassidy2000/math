# The cap-ten Gilbreath silent move is the whole row-three inverse fiber on the 7-wheel

The [depth-45 frontier computation](https://github.com/eliottcassidy2000/math/blob/9e29d8072660511c16786f7b3f3d72d8f59e4ff2/research/nemenyi-gilbreath-cap-ten-frontier-four-admissible-words.md) found two admissible oriented tapes (and their mirrors) differing only by moving offset 78 to 82. The two oriented half-gap tapes merge at their third iterated absolute-difference row. The inverse question is cheaper than the frontier search: **if the entire third row is pinned, there are exactly two preimages of cap ten on the wheel through 7**, even with no endpoint-span condition and allowing arbitrarily many input positions to move. Both preimages have span 292. Fixing the mirrored row gives the mirrored inverse fiber.

The distinction from the [simple endpoint obstruction on the Pollock shell](./littlewood-pollock-two-rotations-beat-prime-height-fence.md) is useful: here the full composed output is pinned, not just one late scalar. The inverse branching depends on its earliest pinned row.

## Inverse certificate

Let D denote unsigned successive differences on half-gaps. A given entry (D³a)_i depends exactly on the four consecutive inputs a_i through a_(i+3). Append a half-gap from 1 through 5 and, from the fourth gap onward, require its new four-letter suffix to give the next pinned entry. At each prefix accumulate the occupied offset residues modulo 3,5,7, deleting a branch if it fills a prime's full residue wheel. The test is necessary for a prime tape above 7, and is precisely the wheel test with no assumption of true prime adjacency. Every admissible prefix has one definite sequence of appended half-gaps, making the count exhaustive. Pinning the span can only add the interval test for the sum of the remaining gaps.

| Wheel through | Whole inverse fiber | Also pin span 292 |
| --- | ---: | ---: |
| 3 | 1536 | 28 |
| 5 | 24 | 4 |
| 7 | 2 | 2 |

Without pinning span the 5-wheel allows exactly 288, 292, 300, 308, 312 and 320. The 7-wheel walk runs through just 242 admissible prefix nodes, including the starting zero and both full tapes. Thus even the span is forced by the third-row readout plus a tiny wheel on this specific fiber. This does **not** replace the larger wheel needed to derive the specific third row from a hot apex, and does not establish occurrence on consecutive primes. The next inverse experiment is to release early output pins or add a genuine new prime successor and measure exactly when larger fibers reopen.

```js
function replay(){
const offsets=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292];
const d=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const W=d(d(d(offsets.slice(1).map((x,i)=>(x-offsets[i])/2))));
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47];
function run(primes, pinSpan){
 const full=primes.map(p=>(1n<<BigInt(p))-1n);let nodes=0,found=[];
 function dfs(g,pos,s,masks){
  nodes++;if(g.length===46){found.push(pos.slice());return;}
  const r=45-g.length;
  for(let a=1;a<=5;a++){
   const s2=s+2*a;if(pinSpan&&(s2+2*r>292||s2+10*r<292))continue;
   if(g.length>=3&&d(d(d([...g.slice(-3),a])))[0]!==W[g.length-3])continue;
   const next=masks.map((M,i)=>M|(1n<<BigInt(s2%primes[i])));if(next.some((m,i)=>m===full[i]))continue;
   g.push(a);pos.push(s2);dfs(g,pos,s2,next);pos.pop();g.pop();
  }
 }
 dfs([], [0],0,primes.map(()=>1n));return {nodes,found};
}
const A=[true,false].map(pin=>P.slice(0,3).map((_,i)=>run(P.slice(0,i+1),pin)));
if(JSON.stringify(A.map(row=>row.map(r=>r.found.length)))!=="[[28,4,2],[1536,24,2]]")throw Error("counts");
for(const {found} of [A[0][2],A[1][2]])if(found.some(p=>p.some((v,i)=>i===15?!(v===78||v===82):v!==offsets[i])))throw Error("wrong preimage");
return A.map(row=>row.map(r=>[r.nodes,r.found.length]));}
console.log(replay());
```
