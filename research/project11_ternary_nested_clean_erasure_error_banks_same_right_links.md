# The optimal 192-, 193-, and 288-read banks can keep the same 27 right links

This answers the nesting question prompted by [Littlewood's 27-link optimum](https://github.com/eliottcassidy2000/math/blob/ec026bc4c8c50d683a0e8b1c03b01daaab26c995/research/project11-pencil-288-sums-exactly-27-right-shore-links.md). Use the [independently labeled 288-read cycle](https://github.com/eliottcassidy2000/math/blob/c67e5f6da87fd5f261a8979e23bc63b5b7a7d880/research/project11_ternary_288_read_bank_exactly_twenty_seven_right_shore_sums.md) as the largest bank. The exact fixed-read minima for clean recovery, one erasure, and one wrong reply are, respectively,
```
192 ⊂ 193 ⊂ 288,
```
where nesting denotes inclusion of query sets. All three banks share the **same 27 specific right-shore links**, and every sum still uses two different meetings on a common named graph.

## Lower bounds

Clean recovery of 192 independent ternary symbols requires 192 scalar reads by dimension. With a single erasure the retained reads must still span, so at least 193 are required. With one wrong answer each individual coordinate must change at least three replies; since every read covers two coordinates, at least 288 are needed. These proofs do not require the banks to be nested.

## A spanning path with an odd cycle at each end

In each nonsplit left block, retain just a Hamilton path from port 0 to port 2. In the six-digit block use 0–3–4–1–5–2; in the eight-digit block use 0–3–5–7–4–1–6–2. Both are already subgraphs of the 288-read bank. In one six-digit block (left line 5 in the replay), instead keep the two disjoint triangles 0–3–4–0 and 2–1–5–2, with one port in each. Retain all 27 right links. The outer cycle of blocks is now a path between the two triangles. The graph spans all 192 digits and has 193 edges.

Deleting any one path edge splits it into two components, each containing one odd triangle. Deleting a triangle edge leaves one connected component containing the other triangle. In the ternary sum map an odd cycle forces the alternating kernel value to be its own negative and hence zero; connectivity propagates zero. So any one erasure is correctable. For the clean bank delete any one triangle edge in advance. That removes no right link, and leaves a 192-read bank with the same injectivity argument.

Nesting does not force a new routing: the change is to cut the cycle *inside* a left block and keep an odd test at either end. This is a statement about the fixed linear observer, not the existence of a common Witt lift.

## Replay

```js
function verify(){

const E=[[0,31],[0,30],[0,53],[0,35],[1,37],[1,47],[1,46],[1,34],[2,28],[2,49],[2,43],[3,33],[3,28],[3,53],[3,34],[4,30],[4,33],[4,35],[4,50],[5,37],[5,35],[5,48],[6,37],[6,32],[6,53],[6,40],[7,50],[7,28],[7,45],[7,33],[8,42],[8,36],[8,44],[8,34],[9,35],[9,47],[9,40],[9,43],[10,42],[10,36],[10,39],[11,50],[11,46],[11,51],[12,51],[12,40],[12,27],[12,45],[13,49],[13,39],[13,32],[14,39],[14,51],[14,27],[15,45],[15,31],[15,44],[16,32],[16,49],[16,38],[16,29],[17,40],[17,44],[17,48],[17,31],[18,27],[18,46],[18,38],[19,41],[19,45],[19,29],[19,43],[20,47],[20,48],[20,52],[21,42],[21,36],[21,39],[22,41],[22,29],[22,51],[22,32],[23,44],[23,33],[23,52],[24,29],[24,38],[24,31],[24,30],[25,41],[25,30],[25,49],[26,38],[26,27],[26,50],[26,52]], order=[0,5,20,1,11,4,3,2,25,19,9,6,13,10,21,8,23,7,15,17,12,14,22,16,18,26,24], colors=[35,48,47,46,50,33,28,49,41,43,40,32,39,42,36,44,33,45,31,40,27,51,29,38,27,38,31], local=[[[0,2],[0,3],[0,4],[1,2],[1,4],[1,5],[2,5],[3,4],[3,5]],[[0,2],[0,3],[0,4],[1,2],[1,4],[1,6],[2,6],[3,5],[3,7],[4,7],[5,6],[5,7]]];
if(new Set(order).size!==27||colors.some((v,j)=>v===colors[(j+26)%27]))throw Error('order');
const read=[], pins=[], blocks=[];
for(let j=0;j<27;j++){
 const u=order[j],L=E.flatMap(([a,b],i)=>a===u?[i]:[]), prev=colors[(j+26)%27], next=colors[j];
 const l=L.find(i=>E[i][1]===prev),r=L.find(i=>E[i][1]===next);if(l===undefined||r===undefined||l===r)throw Error([u,prev,next]);
 const slots=[l,r,...L.filter(v=>v!==l&&v!==r)].flatMap(i=>[2*i,2*i+1]);pins.push([slots[0],slots[2]]);blocks.push(slots);
 for(let [a,b] of local[L.length-3])if(a!==0||b!==2)read.push([slots[a],slots[b]]);
}
const left=read.length;
for(let j=0;j<27;j++)read.push([pins[j][1],pins[(j+1)%27][0]]);
if(left!==261||read.length!==288)throw Error('sizes');
for(let j=0;j<288;j++){const [a,b]=read[j],u=E[a>>1],v=E[b>>1];if((a>>1)===(b>>1)||u[j<left?0:1]!==v[j<left?0:1])throw Error('locality');}
const A=Array.from({length:192},()=>[]);
read.forEach(([a,b],i)=>{A[a].push([b,i]);A[b].push([a,i]);});
if(A.some(a=>a.length!==3))throw Error('degrees');

const H=[], splitter=blocks.findIndex(s=>s.length===6);
for(let j=0;j<27;j++){
 const s=blocks[j];
 if(j===splitter)for(const [a,b] of [[0,3],[3,4],[4,0],[2,1],[1,5],[5,2]])H.push([s[a],s[b]]);
 else {
  const P=s.length===6?[0,3,4,1,5,2]:[0,3,5,7,4,1,6,2];
  for(let t=1;t<P.length;t++)H.push([s[P[t-1]],s[P[t]]]);
 }
}
H.push(...read.slice(left));const edgeId=([a,b])=>[a,b].sort((x,y)=>x-y).join(), bank=new Set(read.map(edgeId));
if(H.length!==193||new Set(H.map(edgeId)).size!==193||H.some(h=>!bank.has(edgeId(h))))throw Error('nest');
const D=Array.from({length:192},()=>[]);
H.forEach(([a,b],i)=>{D[a].push([b,i]);D[b].push([a,i]);});
for(let i=0;i<193;i++){
 const c=new Int8Array(192);for(let v=0;v<192;v++)if(!c[v]){
  const q=[v];let odd=false;c[v]=1;
  for(let k=0;k<q.length;k++)for(let [w,h] of D[q[k]])if(h!==i){
   if(!c[w]){c[w]=-c[q[k]];q.push(w);}
   else if(c[w]===c[q[k]])odd=true;
  }
  if(!odd)throw Error([i,v]);
 }}
if(!(splitter>=0&&H.findIndex(([a,b])=>blocks[splitter].includes(a)&&blocks[splitter].includes(b))<166))throw Error('clean');
return {clean:192,erasure:H.length,wrong:read.length,right:read.length-left,splitLeftLabel:order[splitter]};
}
console.log(verify());
```
