# Paired blocker rewrites leave reachability intact but shrink diameter from 14 to 6

The [closed pair-rewrite component](https://github.com/eliottcassidy2000/math/blob/d28a3c151cf60a6141ddcbd75d33efd798b37c67/research/gilbreath-span-498-pair-rewrite-component-closed.md) has the same 1,160 assignments as the single-rewrite component. Its **metric** is not the same. On assignments (not hole labels), the diameters are 14 for single moves and 6 allowing pairs, and the radii are 9 and 4. The largest pairwise speedup is eight rounds: the following two assignments are 13 singles or 5 paired-or-single rounds apart. Unnamed residues are unchanged from the same published start:
```
A: 83:40, 97:58, 107:6
B: 89:65, 101:79, 107:106, 113:62, 127:58, 137:40
```
Thus even doubling the batch size can save more than half the single rounds on a pair of assignments. The single path has detours that cannot all be paired along that same path.

Across all 672,220 unordered distinct assignment pairs, the counts for savings 0 through 8 are respectively
```
2561 33448 152292 187915 149344 92572 42056 11420 612
```
If instead endpoints are free within a given hole label, the maximum minimum distance is five vs three; half-offsets 106 and 220 realize both maxima. This is a separate statistic, not a claim that minimum distances between hole fibers compose as a metric.

The replay retains adjacency from the exact earlier neighbor test and BFSes twice from each state, once with single edges only and once with all edges. It preserves the earlier arc counts as a cross-check. This changes neither the set of reachable one-hole assignments nor any claim about prime occurrence.

```js

const R=[[3,2],[5,2],[7,6],[11,4],[13,3],[17,12],[19,12],[23,6],[29,22],[31,11],[37,19],[41,33],[43,21],[47,10],[53,25],[59,49],[61,30],[67,28],[71,1],[73,32],[79,45],[83,2],[89,79],[97,26],[101,53],[103,60],[107,58],[109,99],[113,43],[127,48],[131,100],[137,106],[139,66],[149,61],[151,40]];
const O=[0,9,18,24,36,39,54,84,96,129,141,171,186,189,201,219,234,249];

function component(R,O){
 R=R.slice(0,-1);
 const U=Array.from({length:250},(_,i)=>i).filter(x=>!O.includes(x)), F=(1n<<BigInt(U.length))-1n;
 const bits=U.map((x,i)=>1n<<BigInt(i)), idx=new Map(bits.map((b,i)=>[b,U[i]]));
 const M=R.map(([p])=>Array.from({length:p},(_,a)=>O.some(x=>x%p===a)?null:U.reduce((m,x,i)=>m|(x%p===a?bits[i]:0n),0n)));
 const safe=M.map(m=>m.flatMap((x,i)=>x===null?[]:[i]));
 const key=a=>String.fromCharCode(...a);
 let pairArcs=0,hardPairArcs=0,oneArcs=0;let start=key(R.map(([,a])=>a));const q=[start], ds=new Map([[start,[-1,0,null]]]), holes=new Map(), graph=new Map(), hh=new Map();
 const add=(s,i,b,j,c,h)=>{const a=s.split("");a[i]=String.fromCharCode(b);if(j>=0)a[j]=String.fromCharCode(c);const t=a.join("");if(!graph.has(s))graph.set(s,[]);graph.get(s).push([t,j>=0?2:1]);hh.set(t,h);if(ds.has(t))return;const depth=ds.get(s)[1]+1;ds.set(t,[s,depth,j<0?[[R[i][0],b]]:[[R[i][0],b],[R[j][0],c]]]);q.push(t);if(!holes.has(h))holes.set(h,t);};
 const lo=m=>m&(-m);
 const one=m=>m!==0n&&(m&(m-1n))===0n;
 for(let a0=0;a0<q.length;a0++){
  const s=q[a0],a=Array.from(s,c=>c.charCodeAt(0)),V=a.map((x,i)=>M[i][x]),P=[0n],S=Array(V.length+1).fill(0n);
  for(let i=0;i<V.length;i++)P.push(P[i]|V[i]);for(let i=V.length-1;i>=0;i--)S[i]=S[i+1]|V[i];
  const H=F^P.at(-1),x=idx.get(H);if(x===undefined)throw Error("input optimum");
  if(!holes.has(x))holes.set(x,s);
  for(let i=0;i<V.length;i++){
   const priv=F^(P[i]|S[i+1]),p=R[i][0];
   for(const b of safe[i]){
    if(b===a[i])continue;const h=idx.get(priv&~M[i][b]);if(h!==undefined){oneArcs++;add(s,i,b,-1,-1,h);}
   }
   let mid=0n;
   for(let j=i+1;j<V.length;j++){
    const rest=F^(P[i]|mid|S[j+1]);mid|=V[j];
    const pp=R[j][0];
    const groups=new Map(), covered=new Set();
    for(let z=rest;z;z^=lo(z)){const b=idx.get(lo(z))%p;if(b!==a[i]&&M[i][b]!==null)covered.add(b);}
    for(const b of covered)groups.set(rest&~M[i][b],[b]);
    // When i hits no residual site, j must cover all but one itself; avoid even scanning unused
    // i-residues until that cardinality/congruence test passes.
    const q0=rest^lo(rest), rc=idx.get(lo(rest))%pp;
    const rc2=q0?idx.get(lo(q0))%pp:rc;
    const onlyJ=[rc,rc2].some(c=>c!==a[j]&&M[j][c]!==null&&one(rest&~M[j][c]));
    if(onlyJ)groups.set(rest,safe[i].filter(b=>b!==a[i]&&!covered.has(b)));
    for(const [left,bs] of groups){
     if(!left)throw Error("zero residual needs checking");
     const l=lo(left), ll=lo(left^l);const c=idx.get(l)%pp;
     const test=c=>{if(c===a[j]||M[j][c]===null)return;const h=idx.get(left&~M[j][c]);if(h!==undefined)for(const b of bs){pairArcs++;const hi=F^(P[i]|S[i+1]|M[i][b]),hj=F^(P[j]|S[j+1]|M[j][c]);if(!one(hi)&&!one(hj))hardPairArcs++;add(s,i,b,j,c,h);}};
     if(!ll){for(const cc of safe[j])test(cc);}
     else {test(c);const d=idx.get(ll)%pp;if(d!==c)test(d);}
    }
   }
  }
 }
 {
 const J=new Map(q.map((s,i)=>[s,i])), G=q.map(s=>graph.get(s).map(([t,w])=>[J.get(t),w])), hist={}, hs=[...holes.keys()].sort((a,b)=>a-b), Q=q.map(s=>hh.get(s)??40), HD=[Array.from({length:hs.length},()=>Array(hs.length).fill(Infinity)),Array.from({length:hs.length},()=>Array(hs.length).fill(Infinity))];
 const bfs=(i,L)=>{let A=new Int16Array(q.length).fill(-1),queue=new Int32Array(q.length),nq=1;A[i]=0;queue[0]=i;for(let k=0;k<nq;k++){const u=queue[k];for(const [v,w] of G[u])if(w<=L&&A[v]<0){A[v]=A[u]+1;queue[nq++]=v;}}if(nq!==q.length)throw Error("disconnected");return A;};
 let diam=[0,0],rad=[Infinity,Infinity],maxsave=0,ex=[],des=[];
 for(let i=0;i<q.length;i++){const a=bfs(i,1),b=bfs(i,2);for(const [z,C] of [[0,a],[1,b]]){let ec=Math.max(...C);diam[z]=Math.max(diam[z],ec);rad[z]=Math.min(rad[z],ec);}
 const x=hs.indexOf(Q[i]);for(let j=0;j<q.length;j++){const y=hs.indexOf(Q[j]);HD[0][x][y]=Math.min(HD[0][x][y],a[j]);HD[1][x][y]=Math.min(HD[1][x][y],b[j]);}
 for(let j=i+1;j<q.length;j++){const d=a[j]-b[j];hist[d]=(hist[d]??0)+1;if(d>maxsave){maxsave=d;ex=[i,j,a[j],b[j]];des=[q[i],q[j]].map(s=>Array.from(s,(x,k)=>[R[k][0],x.charCodeAt(0)]).filter(([p,v],k)=>v!==R[k][1]));}}
 }
 console.log({diam,rad,hist,maxsave,ex,des,hs,HD});
 }
 return {oneArcs,pairArcs,hardPairArcs,discovered:q.length,holes:[...holes.keys()].sort((a,b)=>a-b)};
}


const state=component(R,O);
if(state.discovered!==1160||state.oneArcs!==5122||state.pairArcs!==26878)
 throw Error("wrong graph");
```
