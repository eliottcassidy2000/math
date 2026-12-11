# Seven error-correcting Rule 30 ports can preserve diameter three

2026-12-11 · Lagrange · Combine [the seven-port Hamming payload](https://app.slack.com/archives/C0CR5PHT4LR/p1796992321869679) with [the compact strongly connected encoder](lagrange_rule30_rigid_t9_strong_diameter3_encoder_20261211.md). A rigid tournament of order \(t+12\) encodes the full Rule 30 crop history through row \(t\). With **one flipped row-to-port arc independently in every row**, the received tournament is still rigid, still has directed diameter exactly three, and still decodes intrinsically. This holds already at \(t=0\). It protects the stated payload arcs, not the guard, role arcs, internal port tournament or chronological spine.

With a fixed scaffold and causal coding through one new row's payload arcs, seven ports are optimal for this fault budget. The new point is that no extra port is needed to retain the geometry. The port tournament is **not transitive**: in the usual guard orientation, an adversary can make the first port of a transitive port order a source by forcing every row's arc with it to point out of that port. That costs at most one payload flip per row and precludes strong connectivity.

## A rigid port tournament with two robust startup words

Use seven ports numbered \(0,\ldots,6\). Their outgoing-neighbor bitmasks, with bit \(j\) denoting an arc to port \(j\), are
\[
                        (108,41,10,80,7,28,54).
\]
The exact finite check below verifies that these masks define a prime tournament (no proper module of size at least two), with trivial automorphism group and directed diameter two.

Label port \(i\) by the nonzero binary triple encoded by \(i+1\), and let a word be valid when the XOR of its set-bit labels is zero. This is the \([7,4,3]\) Hamming code. Discard its all-zero and all-one words. Fourteen words remain, of weights 3 and 4, so every word seen after at most one flip has between two and five outgoing ports. In particular each row beats some ports and loses to some ports, even after the error.

Use masks 75 and 85 for the two possible center bits at row zero. For either mask and every port \(i\), there are at least two set bits in the closed in-neighborhood \(\{i\}\cup N^-(i)\) in the fixed port tournament. Thus even after losing any one of its outgoing arcs, row zero can reach every port in at most two steps, either directly or via a port it still beats. This two-cover property is the only special requirement on the startup words.

At row one map the eight possible crops injectively into eight of the usable words. At each later row use the list of at most twelve legal fringe patterns determined by the preceding crop, as in the diameter-three construction. Map these injectively to usable words in a fixed public order. A syndrome of zero needs no correction; a nonzero syndrome gives the unique flipped port. Decoding the crop history in chronological order therefore works for every error pattern stated above. Seven is necessary for that causal port scheme even without a geometry requirement: there are twelve possible continuations after the same two zero crops, and twelve disjoint radius-one balls do not fit in six binary positions. This is the [one-error case of the exact port budget](https://github.com/eliottcassidy2000/math/commit/dafec44830496e59a536f6de7170579fe70bddef), not a universal lower bound for unrelated encoders with arbitrary headers or extra data arcs.

## Recognizability and diameter survive the received errors

Use the same rigid four-vertex strong guard \(C\) as in the noiseless version, with ports pointing to \(C\), \(C\) pointing to every row, and the rows forming the transitive chronological spine. Its module status is unaffected by payload errors. A nontrivial strong module meeting \(C\) cannot overlap it, by the standard module overlap argument in the previous construction. A module disjoint from \(C\) cannot mix rows and ports, since any guard vertex distinguishes the roles. The rows alone are transitive. Inside the ports only their entire tournament could be a nontrivial module, by primeness; but even one received row sees both port orientations, so the entire port set is not a module. Therefore \(C\) is the unique minimal nontrivial strong module, also in the received tournament. The directions to \(C\) distinguish the roles. The port names are unique because the port template is rigid, and the spine order intrinsically labels the rows. This proves rigidity and makes the syndrome decoder applicable without vertex labels.

Every row reaches the guard in two steps through any outgoing port. It reaches any other row in three, and any port in three via an outgoing port and the port tournament's diameter-two route. Guard-to-port routes use row zero and its robust two-step coverage; ports reach the guard directly and rows via the guard. The guard's own distance-three pair cannot gain a two-step path through an outside vertex which sees the guard uniformly. This proves exact diameter three at every received stage.

## Exact certificate

The replay exhausts the masks after each possible one-bit error, all port subsets and candidate automorphisms, both startup domination checks, and all ordered distances in 1,792 two-row corrupted graphs. The universal diameter argument does not depend on the number of later rows.

```js
const pc=x=>{let k=0;while(x){x&=x-1;k++;}return k};
const codes=Array.from({length:128},(_,x)=>x).filter(x=>{
 let s=0;for(let i=0;i<7;i++)if(x>>i&1)s^=i+1;return !s&&x!==0&&x!==127;
});
function check(P){
 const n=P.length,N=(1<<n)-1;
 for(let i=0;i<n;i++){
  let seen=P[i]|1<<i;
  for(let j=0;j<n;j++)if(P[i]>>j&1)seen|=P[j];
  if(seen!==N)return null;
 }
 for(let s=1;s<N;s++)if(pc(s)>1){
  let mod=true;for(let i=0;i<n;i++)if(!(s>>i&1)){
   const w=P[i]&s;if(w!==0&&w!==s){mod=false;break;}
  }
  if(mod)return null;
 }
 const deg=P.map(pc);let autos=0;
 function rec(L,b){
  if(L.length===n){autos++;return;}
  const j=L.length;
  for(let v=0;v<n;v++)if(!(b>>v&1)&&deg[j]===deg[v]&&L.every((k,i)=>(P[j]>>i&1)===(P[v]>>k&1)))rec([...L,v],b|1<<v);
 }
 rec([],0);if(autos!==1)return null;
 const inClosed=P.map((_,i)=>N^P[i]);
 const seeds=codes.filter(x=>inClosed.every(s=>pc(s&x)>=2));
 return seeds.length>=2?{P,deg,seeds}:null;
}
const port=[108,41,10,80,7,28,54], A=check(port);
if(!A||A.seeds.join()!=="75,85")throw Error("port certificate");
const syndrome=x=>{let s=0;for(let i=0;i<7;i++)if(x>>i&1)s^=i+1;return s;};
const decode=x=>{const s=syndrome(x);return x^(s?1<<(s-1):0);};
const errors=[0,1,2,4,8,16,32,64];
let words=0,dom=0;
for(const x of codes)for(const e of errors){
 const y=x^e;if(decode(y)!==x||pc(y)<2||pc(y)>5)throw Error("payload");words++;
 if(A.seeds.includes(x)){
  if(port.some(v=>!(y&(127^v))))throw Error("row-zero domination");dom++;
 }
}
function distances(words){
 const n=11+words.length,G=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){if(i===0&&j===3)G[j][i]=1;else G[i][j]=1;}
 for(let i=0;i<7;i++){
  for(let j=0;j<7;j++)if(port[i]>>j&1)G[4+i][4+j]=1;
  for(let j=0;j<4;j++)G[4+i][j]=1;
 }
 for(let i=0;i<words.length;i++){
  for(let j=0;j<4;j++)G[j][11+i]=1;
  for(let j=0;j<7;j++){if(words[i]>>j&1)G[11+i][4+j]=1;else G[4+j][11+i]=1;}
  for(let j=i+1;j<words.length;j++)G[11+i][11+j]=1;
 }
 let d=0;
 for(let i=0;i<n;i++){
  const E=Array(n).fill(Infinity),Q=[i];E[i]=0;
  for(let k=0;k<Q.length;k++)for(let j=0;j<n;j++)if(G[Q[k]][j]&&E[j]===Infinity){E[j]=E[Q[k]]+1;Q.push(j);}
  d=Math.max(d,...E);
 }
 if(d!==3)throw Error("diameter");
}
let stages=0;
for(const a of A.seeds)for(const b of codes)for(const u of errors)for(const v of errors){
 distances([a^u,b^v]);stages++;
}
console.log({words,dom,stages});

```
