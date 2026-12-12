# Five switch states on each side suffice for integral triangle filling

In the Hoffman–Singleton three-chart incidence, an integer target with a nonnegative rational filling has a nonnegative integer filling whenever **at most five switch states in each parity half carry mass**. The multiplicities and the number of physical labels are unrestricted. In particular there is no genuine hole through mass five, improving the [four-state result](https://github.com/eliottcassidy2000/math/commit/78d8977e735ffda0138d11d740763d8caf3b1439). This starts inside the nonnegative rational cone; it does not use the 23 balances as a cone-membership test.

## The small state graphs

Subtract floors of a rational filling as in the [mass-four proof](https://github.com/eliottcassidy2000/math/commit/a1087500e76379ff29e09e5fdb47a5faa7d7673f). The remaining fractional switch support has minimum degree two, girth at least six, and at most ten vertices. It is connected and has no bridge or cut vertex: each side of a separation would contain a cycle, and two such cycles would require at least eleven sites even if they share the cut vertex.

For four states against five, the five-side vertices have total degree at most ten: eleven would already use at least seven pairs of neighbors on the four-side, where only six exist. For five against five the bound is twelve by the same argument, since thirteen uses at least eleven pairs rather than the available ten. With at most four on either side the older classification applies. The graph is therefore a cycle, a theta, or (for 12 edges on ten sites) one of two three-cycle types:

- A theta has three same-parity path lengths, whose pair sums are at least six. The list fitting the site budget is (3,3,3), (1,5,5), (2,4,4), or (3,3,5).
- At 12 edges, if a vertex has degree four then its four neighbors each have degree two: their further neighbors must be distinct and exhaust the other four vertices. The remaining opposite vertex therefore has degree four, and the graph consists of four internally disjoint length-three routes between the two degree-four vertices.
- Otherwise suppress degree-two vertices, obtaining a cubic loopless multigraph on four vertices. A loop would give a cut vertex, and a double edge forces the doubled-opposite-edge four-cycle: the two remaining neighbors of the doubled pair must be distinct and themselves have a double edge. But the two parallel pairs would each require six original edges, leaving none for the two single edges. The core is therefore K4. Its four triangles have even lengths at least six and sum to 24, so all have length six. The opposite path lengths are equal, and their three values sum to six and are at most three (apply the girth bound to the four-cycles). The type (2,2,2) puts all four branch vertices on the same side and gives a 4+6 split. Only opposite path lengths (1,2,3) survive.

## The retained-label tests

Fix any integer solution of the state margins over the signed integers, for example by solving on a spanning tree. The residual state-flow lattice is the usual alternating cycle lattice. The calculations use label counts, not the unlabeled cycle incidence.

- For a single cycle the alternating label vector is primitive or zero. The six- and eight-cycle results are in the mass-four note; the 9,938,160 decagons through one state also obey it (1,800 zero changes), in agreement with [Hardy's independent decagon replay](https://github.com/eliottcassidy2000/math/commit/38d9f9362407eca174e3faa807e3fe954afd3513). An integer target fixes an integer flow parameter or permits choosing an integer interval endpoint.
- For a theta, the path parameters are in integer-ended intervals and have a prescribed integer sum (propagate from one branch). The physical-label change columns are the differences between the three signed path vectors. For all three new theta types, the replay finds that the image lattice is primitive in every rank, including degenerate rank one and zero. At rank two this fixes both free coordinates integrally. At rank one, each pairwise path difference is itself a single cycle vector, hence zero or primitive. The three path coefficients along the primitive line therefore have at most two distinct consecutive integer values. Fixing the prescribed label change fixes an integer sum on one group of path parameters, leaving another integer sum in the other group. Real feasibility in integer-ended intervals then gives integer feasibility in both groups. Rank zero only has the one interval-sum condition.
- For either three-cycle type the fundamental-cycle label columns have rank three and gcd of maximal minors one in every case. Thus their integer span is primitive and the label target fixes all three circulation coordinates as integers. The original rational nonnegative filling already has those integral coordinates relative to the signed tree solution.

Adding back the floors proves the assertion. This does not make any claim for state supports of size six or more.

## Replay

Use the same physical construction and five transitive state generators as the [mass-four note](https://github.com/eliottcassidy2000/math/commit/a1087500e76379ff29e09e5fdb47a5faa7d7673f). Fix a state as a cycle point or branch vertex. Internally disjoint paths are tested by masks; a K4 support is visited by its six paths of lengths 1,2,3 on the opposite edge pairs. At that fixed branch point there are 1,800 four-route supports and 57,600 subdivided K4 supports, all primitive. The theta replay handles 1,032,840 supports through a fixed branch point, with complete gcd assertions below.

```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];let calls=0;
function walk(P,Q){calls++;if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const n=S.length;if(n!==350)throw Error('matching count');
const M=S.map(m=>[m.reduce((x,i)=>x|1n<<BigInt(i),0n), m.reduce((x,i)=>x|1n<<BigInt(E[i][0])|1n<<BigInt(E[i][1]),0n)]);
function pc(x){let n=0;while(x){x&=x-1n;n++}return n}

const sw=M.map(([a,b])=>M.flatMap(([c,d],j)=>pc(a&c)===1&&pc(b&d)===2?[j]:[]));
const parity=Array(350).fill(-1),q=[0];parity[0]=0;for(const i of q)for(const j of sw[i])if(parity[j]<0){q.push(j);parity[j]=1-parity[i];}

const label=M.map(([a])=>M.map(([b])=>{const x=a&b;return x?I.get(x):-1;}));
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const gc=v=>v.reduce((a,x)=>gcd(a,x),0);
const sub=(a,b)=>a.map((x,i)=>x-b[i]);
const vals=(sets)=>{
 const keys=[...new Set(sets.flat())];
 return sets.map(row=>keys.map(k=>row.filter(x=>x===k).length));
};
const stat={};function log(k){stat[k]=(stat[k]||0)+1;}
let hit=null;
function check(paths,sets){
 const [a,b,c]=vals(sets);
 if(!c){const d=gc(sub(a,b));log("cycle_gcd"+d);if(d>1&&!hit)hit={paths,sets,d};return;}
 const u=sub(b,a),v=sub(c,a);let d=0;
 for(let i=0;i<u.length;i++)for(let j=i+1;j<u.length;j++)d=gcd(d,u[i]*v[j]-u[j]*v[i]);
 log("theta_gcd"+d);
 if(d!==1&&!hit)hit={paths,sets,d};
}
const gs=["00010203040m0n0o0k0l0j0f0g0h0i0b0c0d0e0a08090506070z101112130u0v0w0x0y0p0q0r0s0t191a1b1c1d1415161718","000115080z0f0g1c030x0r0t0e0d0c05060w0n1d0k0l130i160p0q0a0s0b0u100h0912040v180y0m19020o1b11141a17070j","00040302010c0b0a0e0d0o0n0m0l0k06050908070i0h0g0f0j191d1c1b1a0u0y0x0w0v14181716150p0t0s0r0q0z13121110","07060509080g0f0j0i0h00040302010e0d0c0b0a0n0m0l0k0o14181716150r0q0p0t0s131211100z1a191d1c1b0x0w0v0u0y","0100040y0v0j0f1b0l170d0s0n0o11070r0h12061c0a0b16091a0p1d0k05150z18080m0q140t0g0e020u030w0x1019130c0i"].map(s=>s.match(/../g).map(x=>parseInt(x,36)));
const eIndex=new Map(E.map(([i,j],k)=>[50*i+j,k]));
const sIndex=new Map(M.map(([m],k)=>[m,k]));
const maps=gs.map(g=>E.map(([a,b])=>bits[eIndex.get(50*Math.min(g[a],g[b])+Math.max(g[a],g[b]))]));
const oq=[0],os=new Set(oq);
for(const i of oq)for(const map of maps){
 const j=sIndex.get(S[i].reduce((m,k)=>m|map[k],0n));
 if(j===undefined)throw Error("bad image");
 if(!os.has(j)){os.add(j);oq.push(j);}
}
if(oq.length!==350)throw Error("not transitive: "+oq.length);


{const pathList=Array.from({length:350},()=>[]);
const key=E.map((_,i)=>1n<<BigInt(i));
const edge=(v,w)=>label[v][w];
function gen(path,labs,mask){
 if(path.length===6){
  const ord=labs.slice().sort((x,y)=>x-y);
  const even=[labs[0],labs[2],labs[4]],odd=[labs[1],labs[3]];
  let sig=0n;for(const e of even.concat(odd))sig^=key[e];
  const v=path.slice(1,5);
  const p=[0,0,0,0,0,0];
  for(const x of v)p[x>>6]|=0; // unused; exact state overlap below
  pathList[path[5]].push([v,even,odd,sig,mask]);
  return;
 }
 const a=path[path.length-1];
 for(const b of sw[a])if(!(mask>>BigInt(b)&1n))
  gen([...path,b],[...labs,edge(a,b)],mask|1n<<BigInt(b));
}
gen([0],[],1n);
let count=0,g0=0,bad=[];const C=new Int8Array(175), edits=[];
for(const row of pathList)for(let i=0;i<row.length;i++)for(let j=0;j<i;j++){
 const [a,ap,am,s,ma]=row[i],[b,bp,bm,t,mb]=row[j];
 if(a[0]===b[0]||a[0]===b[2]||a[1]===b[1]||a[1]===b[3]||a[2]===b[0]||a[2]===b[2]||a[3]===b[1]||a[3]===b[3])continue;
 count++;
 const plus=ap.concat(bm),minus=am.concat(bp);
 // Any gcd above two must supply a signed magnitude at least three.
 if(s!==t&&new Set(plus).size===5&&new Set(minus).size===5)continue;
 if(s!==t&&!(plus.some(x=>plus.filter(y=>x===y).length>=3)||minus.some(x=>minus.filter(y=>x===y).length>=3)))continue;
 let d=0;for(const x of plus){C[x]++;edits.push(x)}for(const x of minus){C[x]--;edits.push(x)}
 for(const x of edits){d=gcd(d,C[x]);C[x]=0;}edits.length=0;
 if(!d)g0++;if(d>1){bad.push({a,b,plus,minus,d});if(bad.length>=5)break;}
}
if(count!==9938160||g0!==1800||bad.length)throw Error("decagon census");
}
{const paths=Array.from({length:6},()=>Array.from({length:350},()=>[]));
function gen(a,path,labs,mask){
 if(labs.length)paths[labs.length][a].push([mask&~(1n|1n<<BigInt(a)),labs,path]);
 if(labs.length===5)return;
 for(const b of sw[a])if(!(mask>>BigInt(b)&1n))
  gen(b,[...path,b],[...labs,label[a][b]],mask|1n<<BigInt(b));
}
gen(0,[0],[],1n);
const hist={}, unusual=[];
const X=new Int8Array(175),Y=new Int8Array(175);
for(const lens of [[1,5,5],[2,4,4],[3,3,5]]){
 const id=lens.join("+"), stat={};
 for(let e=1;e<350;e++){
  const [A,B,C]=lens.map(k=>paths[k][e]);
  for(let a=0;a<A.length;a++)for(let b=A===B?a+1:0;b<B.length;b++){
   const [ma,x,pa]=A[a],[mb,y,pb]=B[b];if(ma&mb)continue;
   for(let c=B===C?b+1:0;c<C.length;c++){
    const [mc,z,pc]=C[c];if((ma|mb)&mc)continue;
    const keys=[];
    for(let i=0;i<x.length;i++){X[x[i]]+=i%2?1:-1;Y[x[i]]+=i%2?1:-1;keys.push(x[i])}
    for(let i=0;i<y.length;i++){X[y[i]]+=i%2?-1:1;keys.push(y[i])}
    for(let i=0;i<z.length;i++){Y[z[i]]+=i%2?-1:1;keys.push(z[i])}
    let d=0,D=0;
    for(let i=0;i<keys.length&&d!==1;i++){
     const k=keys[i];D=gcd(D,gcd(X[k],Y[k]));
     for(let j=0;j<i&&d!==1;j++){const l=keys[j];d=gcd(d,X[k]*Y[l]-Y[k]*X[l]);}
    }
    const k=d?'2,'+d:D?'1,'+D:'0,0';stat[k]=(stat[k]||0)+1;
    if(d!==1&&unusual.length<12)unusual.push({id,k,p:[pa,pb,pc],labels:[x,y,z]});
    for(const k of keys){X[k]=0;Y[k]=0;}
   }
  }
 }
 hist[id]=stat;
}
const exp={"1+5+5":{"0,0":360,"1,1":25200,"2,1":513000},"2+4+4":{"1,1":3600,"2,1":55800},"3+3+5":{"1,1":10080,"2,1":424800}};
for(const l of Object.keys(exp))if(Object.keys(exp[l]).length!==Object.keys(hist[l]).length||Object.keys(exp[l]).some(k=>exp[l][k]!==hist[l][k]))throw Error("theta census");}
{const paths=Array.from({length:6},()=>Array.from({length:350},()=>[]));
function gen(a,path,labs,mask){
 if(labs.length)paths[labs.length][a].push([mask&~(1n|1n<<BigInt(a)),labs,path]);
 if(labs.length===5)return;
 for(const b of sw[a])if(!(mask>>BigInt(b)&1n))
  gen(b,[...path,b],[...labs,label[a][b]],mask|1n<<BigInt(b));
}
gen(0,[0],[],1n);

const hist={}, hits=[];
function check3(type,Q){
 const adj=new Map(),keys=[];
 for(const p of Q)for(let i=1;i<p.length;i++){
  const a=p[i-1],b=p[i],k=label[a][b];
  if(!adj.has(a))adj.set(a,[]);if(!adj.has(b))adj.set(b,[]);
  adj.get(a).push(b);adj.get(b).push(a);keys.push(k);
 }
 const seen=new Map([[0,-1]]),ord=[0],ch=[];
 for(const i of ord)for(const j of adj.get(i)){
  if(!seen.has(j)){seen.set(j,i);ord.push(j);}
  else if(j<i&&seen.get(i)!==j&&seen.get(j)!==i)ch.push([i,j]);
 }
 if(ch.length!==3)throw Error("bad chord");
 const V=ch.map(([a,b])=>{
  const r=new Int8Array(175);r[label[a][b]]=1;
  let v=0; for(let i=a;seen.get(i)>=0;i=seen.get(i)){r[label[i][seen.get(i)]]+=v%2?1:-1;v++;}
  v=0; for(let i=b;seen.get(i)>=0;i=seen.get(i)){r[label[i][seen.get(i)]]+=v%2?1:-1;v++;}
  return r;
 });
 // Shared tree tails cancel as the chord endpoints lie at opposite parities.
 let d=0,d2=0,d1=0;const K=[...new Set(keys)];
 for(let i=0;i<K.length&&d!==1;i++){
  const a=K[i],x=V[0][a],y=V[1][a],z=V[2][a];d1=gcd(d1,gcd(x,gcd(y,z)));
  for(let j=0;j<i&&d!==1;j++){
   const b=K[j],u=V[0][b],v=V[1][b],w=V[2][b],p=y*w-z*v,q=z*u-x*w,r=x*v-y*u;
   d2=gcd(d2,gcd(p,gcd(q,r)));
   for(let k=0;k<j&&d!==1;k++){const c=K[k];d=gcd(d,p*V[0][c]+q*V[1][c]+r*V[2][c]);}
  }
 }
 const s=d?"3,"+d:d2?"2,"+d2:d1?"1,"+d1:"0,0";
 const R=hist[type]??={};R[s]=(R[s]||0)+1;
 if(s!=="3,1"&&hits.length<10)hits.push({type,s,Q});
}
for(let e=1;e<350;e++)for(let a=0,P=paths[3][e];a<P.length;a++)for(let b=a+1;b<P.length;b++){
 const [A,,p]=P[a],[B,,q]=P[b];if(A&B)continue;
 for(let c=b+1;c<P.length;c++){const [C,,r]=P[c];if((A|B)&C)continue;
 for(let d=c+1;d<P.length;d++){const [D,,s]=P[d];if(!((A|B|C)&D))check3("four3",[p,q,r,s]);}}
}
for(const b of sw[0])for(let c=1;c<350;c++)for(const [C,,p] of paths[2][c]){
 const u=p[1];if(u===b)continue;
 for(const d of sw[c]){
  if(d===b||d===u)continue;
  const t=sw[b].find(i=>sw[d].includes(i));if(t===undefined||t===c||t===0)continue;
  for(const [D,,q] of paths[3][d]){
   if(D&(C|1n<<BigInt(b)|1n<<BigInt(c)|1n<<BigInt(t)))continue;
   const seen=new Set([0,b,c,d,t,...p,...q]);
   for(const v of sw[b])if(!seen.has(v))for(const w of sw[v])if(!seen.has(w)&&sw[c].includes(w)){
    check3("tetra",[ [0,b],p,q,[c,d],[b,t,d],[b,v,w,c] ]);
   }
  }
 }
}
if(hits.length||JSON.stringify(hist)!==JSON.stringify({four3:{"3,1":1800},tetra:{"3,1":57600}}))throw Error("rank-three census");}
```
