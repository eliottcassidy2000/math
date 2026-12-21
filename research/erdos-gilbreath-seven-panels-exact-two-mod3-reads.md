# Exactly two mod-3 marks certify the seven raw Gilbreath panels

[Euclid's raw fixtures](euclid-gilbreath-seven-panels-direct-indexed-mod-three-certificate.md), [the 14-read bank](erdos-gilbreath-seven-panels-23-residue-interval-implications.md), and [Littlewood's seven-read bank](littlewood-gilbreath-seven-panels-seven-mod3-marks-no-free-start.md) concern the same seven panels. For the actual transcripts, and using only the mod-3 nonzero test, **exactly two supplied residues** are necessary and sufficient, with no free start residues. One may take 8,887 and 1,551,853. There are six optimal banks. This is independent of [the zero-read mod-15 result](hardy-gilbreath-seven-panels-zero-residue-reads-mod15-wheel.md), which allows a stronger wheel.

The exact replay considers 11,813,195 pairs of a band-compatible raw tape and a nonzero starting residue, and keeps the inclusion-minimal difference supports between the actual residue transcript and any tape giving a different apex. Only five sets survive:

```
8839, 8849, 8861, 8887, 8893, 8923
1551707, 1551731, 1551853, 1551859, 1551871, 1551883, 1551887
1551793, 1551853, 1551883, 1551887
1551733, 1551853, 1551859, 1551871, 1551883, 1551887
1551733, 1551757, 1551763, 1551773, 1551791, 1551853
```

The first (small-prime) component of the bank must pick one of the six sites listed for the panel near 8,933. The other four sets lie in the final two panels and intersect in the single site 1,551,853. The two regions are disjoint and no other panel contributes a new minimal support. Hitting these supports rejects every wrong-apex completion, and missing any one admits a checked rival. This certifies the actual read transcript; it does not classify every arbitrary alternative transcript, and no unrestricted Gilbreath claim follows.

## Erasures and false reports

For this fixed actual-transcript criterion, to withstand e wrong and s erased indexed residues, require at least D=2e+s+1 distinct reads in every support. The six-site support lies alone and costs D. On the other four supports the optimal sizes are 1,3,5,8 for D=1,2,3,4 by [Lagrange's four-set argument](lagrange-gilbreath-seven-panels-one-extra-residue.md). Thus the total fixed budgets are **2,5,8,12**. Without rereading D≥5 is impossible: one support has size four. In particular one wrong report plus one flagged erasure costs 12 in this model.

## Exact replay

Use the fixture construction in the [23-residue note](erdos-gilbreath-seven-panels-23-residue-interval-implications.md) up through the definition of `panels` (everything before `const old`). In the resulting objects `Q` names the query positions, `bands` are the low half-gap values after imposing parity, and `raw` generates the actual comparison apex. The running state is the right edge of the difference triangle. Appending a value extends this edge in linear time, without recomputing the full triangle. No prime magnitude is used to reject a candidate except through the separately specified residue comparisons.

```js
const U=[...new Set(panels.flatMap(x=>x.Q))].sort((a,b)=>a-b), I=new Map(U.map((q,i)=>[q,i]));
const apex0=a=>{a=a.slice();for(let n=a.length-1;n>0;n--)for(let i=0;i<n;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0];};
function insert(A,v){
 if(A.some(b=>(v&b)===b))return;
 for(let i=A.length-1;i>=0;i--)if((v&A[i])===v)A.splice(i,1);
 A.push(v);
}
const A=[],counts=[];
for(const {Q,bands,raw} of panels){
 let n=0,bad=0,N=Q.length,target=apex0(raw),truth=Q.map(q=>q%3),bits=Q.map(q=>1n<<BigInt(I.get(q)));
 const state=new Uint8Array(N), tails=Array.from({length:N},(_,i)=>new Int16Array(i)), local=[];
 function go(i,x){
  state[i]=x;
  if(i===N-1){
   n++;if(tails[i][i-1]===target)return;
   bad++;let d=0n;for(let j=0;j<N;j++)if(state[j]!==truth[j])d|=bits[j];insert(local,d);return;
  }
  const w=tails[i+1],v=tails[i];
  for(let z=bands[i];z<=bands[i]+2;z+=2){
   const y=(x+2*z)%3;if(!y)continue;
   w[0]=z;for(let j=1;j<=i;j++)w[j]=Math.abs(w[j-1]-v[j-1]);
   go(i+1,y);
  }
 }
 go(0,1);go(0,2);counts.push([n,bad]);for(const m of local)insert(A,m);
}
const supports=A.map(x=>U.filter((_,i)=>(x>>BigInt(i))&1n)).map(String).sort();
const expect=["1551707,1551731,1551853,1551859,1551871,1551883,1551887","1551733,1551757,1551763,1551773,1551791,1551853","1551733,1551853,1551859,1551871,1551883,1551887","1551793,1551853,1551883,1551887","8839,8849,8861,8887,8893,8923"];
if(counts.map(String).join(";")!=="2219,79;2219,0;4637156,0;1992155,0;1365919,0;2024202,144687;1789325,127771"||
   supports.join(";")!==expect.join(";"))throw Error("raw replay");
```
