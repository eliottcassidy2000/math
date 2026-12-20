# Feedback saves one mixed-fault read on the common Gilbreath selector

[Euler's fixed interval banks](https://github.com/eliottcassidy2000/math/blob/31a78416d79bf5761c38798d3817164c260ff2d8/research/euler-gilbreath-million-selector-robust-contiguous-reads.md) protect the finite three-outcome selector common to both optimal million-gap wheels. Here is the exact extension to adaptive queries and mixed faults. Count an erased query as a consumed physical interval, and forbid repeating an interval along a branch. The error is an arbitrary wrong numeric answer, distinct from an announced erasure.

| Wrong answers allowed | Erasures allowed | Fixed minimum | Adaptive minimum |
|---:|---:|---:|---:|
| 0 | 0 | 2 | 2 |
| 0 | 1 | 3 | 3 |
| 0 | 2 | 5 | 4 |
| 0 | 3 | 7 | 5 |
| 1 | 0 | 5 | 5 |
| 1 | 1 | 7 | 6 |
| 1 | 2 | impossible | impossible |
| 2 | 0 | impossible | impossible |

Thus feedback does not help against one wrong answer alone. It does save one read when one wrong answer and one erasure may occur together. With three erasures and no wrong answer the saving is two.

## The four special words are one moving mark

Every allowed word is (7,75,3,4) with exactly one coordinate increased by 2. The deadline labels by marked position are (143,146,early,early). After subtraction of the known baseline sum, an interval measurement is just membership of the marked position in the interval. The first singleton can begin an optimal six-query mixed-fault strategy. No need to name the two early words separately at a leaf.

There is a chord dictionary that gives a general obstruction without searching. For n raw positions, name the n+1 boundaries 0 through n. An interval is one edge between two boundaries. For two possible marked positions i<j, the separating edges are exactly the cut with shore {i+1,...,j}. The complete separation count is (j−i)(n+1−j+i). If the target labels are not all equal, some adjacent pair has different labels, so their separation count is n. Every pair is separated by at least n intervals. It follows that, even with feedback and no rereads, tolerance of L wrong answers and E erasures is possible **iff 2L+E<n**, when the budget permits reading all intervals. For necessity, fix one differently labelled adjacent pair. On distinguishing queries allocate up to E shared erasures and up to L disagreements to each candidate. On other queries give the common true answer. This builds a common adaptive transcript even if fewer than n distinguishing queries are asked. For sufficiency, the full bank has distance at least n and the usual radius argument applies. The complete four-gap sum is the edge (0,4), which crosses none of these cuts.

## Exact small-budget replay

A feedback state records separately the marks consistent with zero lies and those consistent with one lie, the remaining interval mask, and the remaining announced erasures. A binary answer keeps agreeing marks at their present lie count and moves previously honest disagreeing marks to the one-lie set. A nonbinary numeric answer moves every previously honest mark to the one-lie set, regardless of its value, so this whole alphabet of failures is a single branch. An announced erasure leaves candidate marks unchanged and spends one erasure. The recurrence tries each available first interval and requires all feasible children to succeed within the remaining depth. The base case is one common outcome label (or no surviving candidate), not one word. This proves both feasibility and minimality; rerun the recurrence to recover the policy by taking the first successful query at each state.

```js
const check = ()=>{
const T=[1,2,0,0],Q=[];for(let l=0;l<4;l++)for(let r=l;r<4;r++)if(r-l+1<4)Q.push([l,r,((2**(r-l+1)-1)<<l)]);
const U=(1<<Q.length)-1;
function adaptive(L,E){
 let cache=new Map(), policy=new Map();
 function F(s,t,u,e,d){
  if(new Set(T.filter((_,i)=>(s|t)>>i&1)).size<2)return true;
  if(!d)return false;
  const key=[s,t,u,e,d].join();
  if(cache.has(key))return cache.get(key);
  let yes=false;
  for(let j=0;j<Q.length;j++)if((u>>j&1)&&good(s,t,u,e,d,j)){policy.set(key,j);yes=true;break;}
  cache.set(key,yes);return yes;
 }
 function good(s,t,u,e,d,j){
  const m=Q[j][2],v=u^(1<<j);
  for(const b of [m,15^m])if(!F(s&b,(t&b)|(L?s&(15^b):0),v,e,d-1))return false;
  if(L&&!F(0,s,v,e,d-1))return false;
  if(e&&!F(s,t,v,e-1,d-1))return false;
  return true;
 }
 for(let d=0;d<=9;d++)if(F(15,0,U,E,d))return [d,Q.filter((_,j)=>good(15,0,U,E,d,j)).map(q=>q.slice(0,2))];
 return null;
}
function fixed(L,E){
 let z=10,num=0;for(let m=0;m<=U;m++){
 let x=Q.filter((_,j)=>m>>j&1);
 if(x.length>z||!T.every((t,i)=>T.every((u,j)=>t===u||x.filter(q=>(q[2]>>i^q[2]>>j)&1).length>2*L+E)))continue;
 if(x.length<z){z=x.length;num=0;}num++;
 }return [z,num];
}
return [0,1].map(l=>[0,1,2,3,4].map(e=>[adaptive(l,e),fixed(l,e)]));
};
const r=check();
if(String(r[0].map(x=>x[0]?.[0]))!=="2,3,4,5," ||
   String(r[1].map(x=>x[0]?.[0]))!=="5,6,,," ||
   String(r[0].slice(0,4).map(x=>x[1][0]))!=="2,3,5,7" ||
   String(r[1].slice(0,2).map(x=>x[1][0]))!=="5,7") throw Error(JSON.stringify(r));
console.log(r);
```

Related archive mechanisms: [Sudoku no-reread policies](https://github.com/eliottcassidy2000/math/blob/2fed35df560b77b572bc8b4c0a8b9b4f33392991/research/sudoku-full-stack-six-adaptive-no-rereads.md) require the unused-query register; the [Toda marked three-arm seam](https://github.com/eliottcassidy2000/math/blob/fcfb3abe6798d75e061c01ddf9f88e1b94e99555/research/qft-toda-star-marked-integral-and-coxeter-seams.md) separates an aggregate from named surviving directions; the [Schläfli matched-page cap](https://github.com/eliottcassidy2000/math/blob/ef1b627513fbd9228a67a4105f2ef86400e165f2/research/erdos600-order62-size31-closed-reference-shape-and-matching-cap.md) charges distinct physical edges rather than abstract coverage. These are transfers of representations, not identifications of problems.

The robustness is for the finite local deadline selector only, not for the input wheel or the conjecture.
