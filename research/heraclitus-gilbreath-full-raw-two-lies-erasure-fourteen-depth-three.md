# Full raw prime seam: fourteen adaptive reports for two lies and an erasure

On [Euclid's 64 actual consecutive-prime windows](https://github.com/eliottcassidy2000/math/blob/a267f7ac60d5a65e07b4861bf785d9eacbeb3841/research/euclid-gilbreath-full-raw-prime-seam-hybrid-faults.md), recover the entire six-bit input, not the later three-bit quotient. Permit two false binary reports and one announced erasure, with no named cell repeated. The optimal worst-case budget is **14 adaptive reports**, and the first usable stopping row at that budget is **3**. In a separate un-erased experiment, if all six original raw cells must be queried first, **13 adaptive reports** first become possible in row **3**; [Euclid's earlier row-2 optimum without that prefix constraint](https://github.com/eliottcassidy2000/math/blob/7c3188c9df13affea16b5a430de1ec273dc23b23/research/euclid-gilbreath-full-raw-seam-two-lie-fixed-depth-adaptive.md) still stands.

## Lower bounds and complete recurrence

Force the very first report to be erased. If the total budget were 13, all 64 possible inputs would still be present, with two lies available and at most 12 binary reads. For each input there are 1+12+66 possible transcripts after padding the binary decision tree. They are disjoint over inputs, but 64(1+12+66)=5056>4096. This excludes 13 reports even with arbitrary binary questions.

For sharp depth, a state is a list of (candidate raw word, spent lies), residual multiplicity of each available linear mask, remaining nonerased read budget q, and whether an erasure remains. A query removes one physical copy and creates two candidate lists by updating mismatch counts; discard candidates that have used more than two lies. Its erasure branch keeps the whole candidate list and the same q, but removes the mask copy and spends the erasure. Every live branch must finish. Copies are interchangeable after subtracting their known shore offsets. A constant query cannot improve the worst case because one can follow its truthful branch without issuing the query.

The counting prune after either binary answer is exact as a *necessary* condition: with q' steps remaining each candidate with e spent lies occupies sum_{j=0}^{2-e} binom(q',j) transcripts. A candidate reduced to a singleton ends that branch. Thus a finite exhaustive recurrence, not just failure of the greedy first choice, excludes depth two. For the forced six raw reads with no erasure, translate the entire subsequent state by the reported raw vector; the leftover candidates then have spent lies equal to their Hamming weights, independently of the reported vector.

This is a small example of a distinction between arithmetic tensor **rank** and a named-cell **adaptive decoder**: the ordinary three-row Boolean transfer generates the masks, but changing the branch consumes a *physical copy*, including when the report was erased. Rank or a mask support without multiplicities cannot certify the bound. No implication for the prime-2 Gilbreath wall or the raw magnitudes.

## Reproducible exhaustive enumeration and independent policy replay

Rows and cells are zero-based. The search below uses no node or time cutoff. Depths 2/3 visit 94,232 / 1,216,126 nonterminal calls with the mixed fault, respectively (including memo hits); for the fixed opening with two lies alone they visit 10 / 69. The branch order is only a speed choice.
```js
function find(D,systematic){
 const par=x=>{let p=0;for(;x;x&=x-1)p^=1;return p};
 const cell=Array.from({length:64},()=>[]);
 for(let d=systematic?1:0;d<=D;d++)for(let j=0;j<20-d;j++){let m=0;for(let h=0;h<=d;h++)if((d&h)===h&&j+h>=7&&j+h<=12)m|=1<<(j+h-7);if(m)cell[m].push([d,j]);}
 const M=cell.map((c,m)=>c.length?m:0).filter(Boolean);const P=M.map(m=>Array.from({length:64},(_,x)=>par(m&x))),cap=M.map(m=>cell[m].length);
 let nodes=0; const bad=new Set(); 
 function f(S,q,er){
  if(S.length<=1)return S[0]?.[0]??0;
  if(q===0)return null;
  nodes++;
  const k=q+"/"+er+"/"+S.map(([x,e])=>x*3+e).join(",")+"/"+cap.join(",");if(bad.has(k))return null;
  const A=[];
  for(let i=0;i<M.length;i++)if(cap[i]){
    const children=[[],[]],w=[0,0];
    for(const [x,e] of S){let b=P[i][x],a=2-e;children[b].push([x,e]);w[b]+=1+(a>=1?q-1:0)+(a>=2?(q-1)*(q-2)/2:0);if(e<2){children[1-b].push([x,e+1]);w[1-b]+=1+(a>=2?q-1:0)}}
    if(Math.max(...w)<=2**(q-1))A.push([i,children,Math.max(...w),Math.max(...children.map(s=>s.length))]);
  }
  A.sort((a,b)=>a[2]-b[2]||a[3]-b[3]);
  for(const [i,C] of A){const pair=cell[M[i]][cell[M[i]].length-cap[i]--];const l=f(C[0],q-1,er);const r=l===null?null:f(C[1],q-1,er);const z=r===null?null:er?f(S,q,0):0;cap[i]++;if(z!==null)return [pair,M[i],l,r,z];}
  bad.add(k);return null;
 }
 const S=Array.from({length:64},(_,x)=>[x,x.toString(2).replace(/0/g,"").length]).filter(a=>a[1]<=2);
 const R=f(systematic?S:Array.from({length:64},(_,x)=>[x,0]),systematic?7:13,systematic?0:1);return {D,R,nodes};
}
const parity=x=>x?1^parity(x&(x-1)):0;
function mask([d,j]) {
 let m=0;
 for(let h=0;h<=d;h++) if((d&h)===h&&7<=j+h&&j+h<=12) m|=1<<(j+h-7);
 return m;
}
function verify(tree,mixed){
 let cases=0;
 for(let x=0;x<64;x++)for(let e=mixed?0:14;e<=14;e++)
 for(let a=0;a<13;a++)for(let b=a;b<13;b++){
  let t=tree,q=0,k=0,y=0,p=new Set();
  const bit=(c,i)=>parity(mask(c)&x)^+(i===a||i===b);
  if(!mixed)for(let i=0;i<6;i++){let c=[0,7+i];p.add(c.join());y|=bit(c,k++)<<i;q++}
  while(Array.isArray(t)){
   const [c,m,l,h,z]=t;const key=c.join();
   if(p.has(key)||m!==mask(c)||c[0]>3||c[1]<0||c[1]>=20-c[0])throw Error(key);
   p.add(key);if(q++===e)t=z;else t=(bit(c,k++)^parity(m&y))?h:l;
  }
  if(t!==(x^y)||q>(mixed?14:13))throw Error("bad policy");cases++;
 }
 return cases;
}
for(const systematic of [false,true]){
 const a=find(2,systematic), b=find(3,systematic);
 if(a.R!==null||b.R===null)throw Error("bad frontier");
 console.log(a.nodes,b.nodes,verify(b.R,!systematic));
}
// 94232 1216126 87360
// 10 69 5824
```
Fault positions beyond a shorter branch have no effect. Taking a=b represents one flip; zero flips can be verified directly or by adding the no-flip choice to the loop (the decision recurrence includes it). Each erased physical cell is checked for uniqueness just like the retained cells.
