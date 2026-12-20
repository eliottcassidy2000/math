# Feedback saves one attempt for two erasures on the named tetrahedron

Use the actual four cut layers, same ten-test base wheel, and six distinct physical intervals of [Shannon's tetrahedral certificate](https://github.com/eliottcassidy2000/math/blob/3d3ae243134ea8393620c3abc6f77a0d650d1eab/research/shannon-gilbreath-two-million-tetrahedral-one-wrong-interval-bank.md). Their two left cuts have shifts in {0,−2}, and two right cuts have shifts in {0,+2}. The interval bit reports equality of displacements, modulo three. Equality on the four vertices forces actual zero. This extension restricts the **query universe to the six named intervals**. Other endpoints could offer additional physically distinct queries that separate the same witnesses.

| Faults | Fixed named bank | Adaptive named bank |
|---|---:|---:|
| none | 2 | 2 |
| one announced erasure | 4 | 4 |
| two announced erasures | 6 | 5 |
| one silent wrong bit | 6 | 6 |
| one wrong bit and one erasure | impossible | impossible |

For two erasures, ask the four cross intervals in a cycle. Reject on an observed mismatch. With at least three survivors, the graph is connected. With just two survivors, either they are opposite and each forces its two endpoints to zero, or they are adjacent and force their three endpoints to zero. In the latter case the isolated vertex has a still-unused same-type chord into the zero component. Ask it. Both erasures have already occurred, so the fifth answer finishes the certificate. This is stronger than the ordinary statement that the tetrahedron tolerates two erasures: the worst branch does not need its last edge.

Four attempts cannot suffice on these named edges. Let the first answer survive and agree with reference. Among all possible remaining queries there is only one edge complementary to that first edge in its set of touched vertices. An adversary erases it if asked and fills the balance of the two erasures elsewhere so that at most two answers survive through attempt four. If the complementary edge is never asked it can erase any two later queries. The two survivors are not a matching and leave a vertex untouched. The verified pure two-gap witness at that vertex is indistinguishable; this lower bound invokes actual bad tapes rather than unverified nonzero cut assignments.

## Replay of the other adaptive bounds

For sufficiency one may pessimistically label **all** nonzero assignments as bad, whether or not they occur on prime tape completions. For necessity use only the actual zero assignment and the four independently verified single-cut bad witnesses. On the six named edges their response vectors are the singleton vertex cut vectors. Both finite games give the same table of adaptive costs. The state keeps zero-error and one-error candidates separately, tracks used physical intervals, and branches on the binary report and any allowed announced erasure. The mixed regime is impossible since the transcript can erase one of a singleton witness's three distinguishing edges and split the other two disagreements evenly between the true and false hypotheses. The checker also distinguishes the unrestricted physical-instrument frontier computed for [prime tests and exact gap reads](https://github.com/eliottcassidy2000/math/blob/9e28ca690a4b3e06e402c3c21af785f37111f0ee/research/gilbreath-two-million-adaptive-joint-erasure-frontier.md): interval queries are a different permitted operation.

```js
const audit = ()=>{
const Q=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)Q.push([i,j]);
const R=Array.from({length:16},(_,m)=>Array.from({length:4},(_,j)=>m>>j&1?j<2?1:2:0));const ALL=65535,mask=Q.map(([i,j])=>R.reduce((s,c,m)=>s|((c[i]===c[j])<<m),0));
function calc(l,e,all=ALL){const memo=new Map();function ok(s,t,u,e,d){
const joined=s|t;if(!(joined&1)||!(joined&~1))return true;if(!d)return false;
const key=[s,t,u,e,d].join();if(memo.has(key))return memo.get(key);
let v=false;for(let i=0;i<Q.length;i++)if((u>>i&1)&&go(s,t,u,e,d,i)){v=true;break;}memo.set(key,v);return v;}
function go(s,t,u,e,d,i){for(const a of [mask[i],ALL^mask[i]])if(!ok(s&a,(t&a)|(l?s&(ALL^a):0),u^(1<<i),e,d-1))return false;return !e||ok(s,t,u^(1<<i),e-1,d-1);}
for(let d=0;d<=6;d++)if(ok(all,0,63,e,d))return [d,Q.filter((_,i)=>go(all,0,63,e,d,i))];return null;}
return [0,1].map(l=>[0,1,2,3].map(e=>[calc(l,e),calc(l,e,1|2|4|16|256)]));
};
const res=audit().map(x=>x.map(y=>y.map(t=>t===null?null:t[0])));
if(JSON.stringify(res)!=='[[[2,2],[4,4],[5,5],[null,null]],[[6,6],[null,null],[null,null],[null,null]]]')throw Error(JSON.stringify(res));
```

The full-interval next test is whether the three left endpoints in the longer bad-witness range are interchangeable in the true linked-path replay. Merely giving the same possible shift set at each endpoint does not certify that substituting one cut for another preserves the row. This note does not claim an unrestricted five-attempt lower bound, and it does not extend the finite certificate beyond the recorded prefix.
