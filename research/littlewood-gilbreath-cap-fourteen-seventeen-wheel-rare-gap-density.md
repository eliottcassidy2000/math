# The 17-wheel cap14 recurrent core: exact winding length and rare-14 density

Extension of [our shared cap14/cap15 core and 19-wheel extinction](littlewood-gilbreath-caps-fourteen-fifteen-common-recurrent-core-extinction.md). On W=255255, the cap14 (and cap15) recurrent core of the positive-third-difference automaton has 713376 vertices, 1042552 arcs and precisely 15 wrap edges. Every projected cycle has positive span wW where w is its number of wraps. The results below are exact finite-wheel cycle statements. No actual prime occurrence.

**Shortest nonempty closed walk:** 24476 arcs, obtained by a single winding. Indeed the 15 diagonal wrap-to-itself shortest lengths are 24478, 24477, 24478, 24477, 24478, 24477, 24477, 24479, 24478, 24478, 24477, 24476, 24477, 24476, 24476. Every multicycle winding at least twice needs at least ceil(2W/14)=36465 arcs. Greatest single-winding length is 47496.

**Rare letter 14:** every closed walk with w windings needs at least 304w appended gaps equal to 14. This is a stronger requirement than merely one occurrence because cap13 has no 17-wheel recurrence. Furthermore the exact minimum cyclic density of half-gap14 is **304/43650 = 152/21825**. It is achieved on the unique minimum-cost diagonal wrap type, from phase255251 with trailing triple (12,13,12) to phase4 by appending8, with 304 marked letters and 43650 arcs. The cap15 extra letter cannot occur in this shared core, so both caps have the identical minimum.

## Proof and compressed wrap law

For each wrap edge i, start at its head and propagate in increasing phase using only nonwrap arcs, then stop at the tail of j. Count the first wrap's letter/length inside its segment cost. Every closed walk decomposes into these directed segments, including adjacent different wraps. Minimize the number C_ij of 14s and among ties maximize length L_ij. Since the phase increases strictly between wraps, ordinary DAG DP is exact.

The min-cost matrix is additive:
- row corrections 0,-1,1,-1,0,0,-1,0,-1,0,-1,0,0,-1,0;
- columns 306,306,307,307,305,306,306,305,305,306,306,307,306,306,307.
Thus C_ij=a_i+b_j; a closed wrap walk has total cost sum_i(a_i+b_i), counted with multiplicities. Min diagonal is 304, and exactly one diagonal type attains it. Its longest minimum-cost length is 43650.

This does not yet exclude a denser cost but proportionally longer walk. To do so score each arc by 43650·1[d=14]−304. In the same phase DAG minimize total score across each ordered wrap pair. All 225 minima are nonnegative (in fact the resulting score matrix is itself additive); diagonal minima are 86388, 43042, 173384, 86692, 43346, 87300, 44866, 43346, 0, 87300, 43346, 130646, 88516, 45170, 132470. Index8 (zero-based) is the unique zero diagonal. Hence every closed walk has nonnegative total score and rare-14 density at least 304/43650. The previous minimum-cost segment provides equality. No extrapolation of a scalar density or independent per-wrap approximation.

Peer connection: [Euclid's rare-13 winding tariff](https://github.com/eliottcassidy2000/math/commit/87c891305d2797b41347d2d437be5a17cf5fef2c) at W13 is 4/2795, on a different core. The jump to 304 rare letters at W17 is a real finite-wheel structural transition. It does not explain by itself the extinction at19. Kaczynski's exact min-plus transport potentials similarly use a telescoping arc cost instead of a scalar time table. The [Rule30 quiet-seam clock](../05-knowledge/results/rule30_quiet_seam_flip_ceiling_23_linear_states_20261211.md) gives a precedent for lifting recurrence before transients; the [cap14 reflected veto](gilbreath-all-infinite-cap14-reflected-lifts-mod-three-veto.md) illustrates testing a prime shelf only on extendable states; the [Nim39 prime-cycle synthesis](../05-knowledge/results/nim39_fraction_dynamics_20261210/SYNTHESIS.md) retains physical winding marks rather than conflating a cyclic quotient with a full unfolding.

## Replay

The first code obtains the 15-wrap path data including shortest/longest length and the additive rare-letter matrix. The second gives the exact rational density certificate. All arithmetic in the objective is exact integer within safe JS range.
```js
function run(){

const H=14,W=15015,N=H**3,idx=(a,b,c)=>((a-1)*H+b-1)*H+c-1,T=[],A=[],R=[];
for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++){T.push([a,b,c]);A.push([]);R.push([]);}
for(let k=0;k<N;k++){let [a,b,c]=T[k];for(let d=1;d<=H;d++){let x=Math.abs(a-b),y=Math.abs(b-c),z=Math.abs(c-d),v=Math.abs(Math.abs(x-y)-Math.abs(y-z));if(v&&v%3===0){let j=idx(b,c,d);A[k].push([j,d]);R[j].push([k,d]);}}}
const P0=new Uint8Array(W);for(let x=0;x<W;x++){let a=x,b=W;while(b)[a,b]=[b,a%b];P0[x]=+(a===1);}
let map0=new Int32Array(N*W),states=[];
for(let t=0;t<N;t++){if(!A[t].length&&!R[t].length)continue;let [a,b,c]=T[t];for(let x=0;x<W;x++)if(P0[x]&&P0[(x+a)%W]&&P0[(x+a+b)%W]&&P0[(x+a+b+c)%W]){let s=t*W+(x+a+b+c)%W;map0[s]=states.length+1;states.push(s);}}
let edges=states.map(()=>[]),ind=new Uint8Array(states.length);
for(let k=0;k<states.length;k++){let s=states[k],t=Math.floor(s/W),x=s%W;for(let [tt,d] of A[t]){let v=map0[tt*W+(x+d)%W]-1;if(v>=0){edges[k].push([v,d]);ind[v]++;}}}
let Q=states.map((_,i)=>i).filter(i=>!ind[i]);for(let h=0;h<Q.length;h++)for(let [v] of edges[Q[h]])if(--ind[v]===0)Q.push(v);
let active=new Uint8Array(states.length);for(let i=0;i<states.length;i++)if(ind[i])active[i]=1;let reverse=states.map(()=>[]),out=new Uint8Array(states.length);for(let i=0;i<states.length;i++)if(active[i])for(let [v,d] of edges[i])if(active[v]){out[i]++;reverse[v].push(i);}let stack=[];for(let i=0;i<states.length;i++)if(active[i]&&!out[i])stack.push(i);for(let j=0;j<stack.length;j++){let v=stack[j];if(!active[v])continue;active[v]=0;for(let u of reverse[v])if(active[u]&&--out[u]===0)stack.push(u);}
let live=states.map((_,i)=>i).filter(i=>active[i]),newid=new Int32Array(states.length).fill(-1);live.forEach((v,i)=>newid[v]=i);
let G=live.map(i=>edges[i].filter(([v])=>active[v]).map(([v,d])=>[newid[v],d])),V=live.map(i=>{let s=states[i];return{phase:s%W,last:T[Math.floor(s/W)]}}),Wnew=W;
function lift(p){let n=V.length,mp=new Int32Array(n*p).fill(-1),U=[];for(let i=0;i<n;i++){let [a,b,c]=V[i].last;for(let r=0;r<p;r++)if(r&&((r-c)%p+p)%p&&((r-c-b)%p+p)%p&&((r-c-b-a)%p+p)%p){mp[i*p+r]=U.length;U.push([i,r])}}let E=U.map(([i,r])=>G[i].map(([j,d])=>[mp[j*p+(r+d)%p],d]).filter(([j])=>j>=0)),ind=new Uint8Array(U.length),out=new Uint8Array(U.length);for(let row of E)for(let [j] of row)ind[j]++;let Q=[];for(let j=0;j<U.length;j++)if(!ind[j])Q.push(j);let len=new Int32Array(U.length),mx=0;for(let i=0;i<Q.length;i++){let u=Q[i];for(let [v] of E[u]){len[v]=Math.max(len[v],len[u]+1);mx=Math.max(mx,len[v]);if(--ind[v]===0)Q.push(v)}}let live=new Uint8Array(U.length);for(let i=0;i<U.length;i++)if(ind[i])live[i]=1;let rev=U.map(()=>[]);for(let i=0;i<U.length;i++)if(live[i])for(let [j] of E[i])if(live[j]){out[i]++;rev[j].push(i)}let stack=[];for(let i=0;i<U.length;i++)if(live[i]&&!out[i])stack.push(i);for(let i=0;i<stack.length;i++){let j=stack[i];live[j]=0;for(let u of rev[j])if(live[u]&&--out[u]===0)stack.push(u)}let I=U.map((_,i)=>i).filter(i=>live[i]),newid=new Int32Array(U.length).fill(-1);I.forEach((v,i)=>newid[v]=i);let res={p,states:U.length,arcs:E.reduce((m,e)=>m+e.length,0),Kahn:Q.length,core:I.length,maxPath:mx};let inv=0;while(Wnew*inv%p!==1)inv++;V=I.map(j=>{let[i,r]=U[j],v=V[i];return{phase:v.phase+Wnew*((((r-v.phase)%p+p)%p)*inv%p),last:v.last}});G=I.map(j=>E[j].filter(([k])=>live[k]).map(([k,d])=>[newid[k],d]));Wnew*=p;return res}


lift(17);let w=[];for(let i=0;i<V.length;i++)for(let[j,d]of G[i])if(V[j].phase<V[i].phase)w.push([i,j,d]);let order=V.map((_,i)=>i).sort((i,j)=>V[i].phase-V[j].phase),C=[],S=[],L=[],LL=[];
for(let i=0;i<w.length;i++){let[u,v,d]=w[i],a=new Int32Array(V.length).fill(1e9),b=new Int32Array(V.length).fill(1e9),k=new Int32Array(V.length).fill(-1),l=new Int32Array(V.length).fill(-1);a[v]=+(d===14);b[v]=1;k[v]=1;l[v]=1;for(let x of order)if(b[x]<1e9)for(let[y,g]of G[x])if(V[y].phase>V[x].phase){b[y]=Math.min(b[y],b[x]+1);l[y]=Math.max(l[y],l[x]+1);let c=a[x]+(g===14);if(c<a[y]){a[y]=c;k[y]=k[x]+1}else if(c===a[y])k[y]=Math.max(k[y],k[x]+1)}C.push(w.map(([x])=>a[x]));S.push(w.map(([x])=>b[x]));L.push(w.map(([x])=>l[x]));LL.push(w.map(([x])=>k[x]));}
return {wraps:w.map(([i,j,d])=>[V[i].phase,V[j].phase,V[i].last,d]),C,S,L,LL,shortest:Math.min(...S.map((row,i)=>row[i])),longest:Math.max(...L.map((row,i)=>row[i]))}

}
let r=run();console.log(r);
```

For the score certificate, use the same graph setup down to lift(17), then the following independent loop:
```js
lift(17);let w=[];for(let i=0;i<V.length;i++)for(let[j,d]of G[i])if(V[j].phase<V[i].phase)w.push([i,j,d]);let order=V.map((_,i)=>i).sort((i,j)=>V[i].phase-V[j].phase),n=w.length;
let num=304,den=43650,trace=[],lastMatrix=null;
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
for(let iter=0;iter<16;iter++){let mat=[],counts=[],lens=[];
for(let i=0;i<n;i++){let [u,v,d]=w[i],S=new Float64Array(V.length).fill(Infinity),C=new Int32Array(V.length),L=new Int32Array(V.length);C[v]=+(d===14);L[v]=1;S[v]=C[v]*den-num;for(let x of order)if(S[x]!==Infinity)for(let[y,g]of G[x])if(V[y].phase>V[x].phase){let c=C[x]+(g===14),l=L[x]+1,z=c*den-l*num;if(z<S[y]||(z===S[y]&&l>L[y])){S[y]=z;C[y]=c;L[y]=l}}mat.push(w.map(([x])=>S[x]));counts.push(w.map(([x])=>C[x]));lens.push(w.map(([x])=>L[x]));}
let dist=Array(n).fill(0),pred=Array(n).fill(-1),last=-1;for(let k=0;k<n;k++){last=-1;for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(dist[j]>dist[i]+mat[i][j]){dist[j]=dist[i]+mat[i][j];pred[j]=i;last=j}if(last<0)break}
if(last<0){lastMatrix={mat,counts,lens,dist};trace.push({num,den,certified:true,diag:mat.map((a,i)=>a[i]),additive:mat.every((row,i)=>row.every((e,j)=>e===mat[i][0]+mat[0][j]-mat[0][0]))});break}
let x=last;for(let z=0;z<n;z++)x=pred[x];let cycle=[],y=x,c=0,l=0;do{let u=pred[y];cycle.push([u,y]);c+=counts[u][y];l+=lens[u][y];y=u}while(y!==x);if(c*den>=l*num)throw Error("negative?");trace.push({num,den,c,l,cycle});let g=gcd(c,l);num=c/g;den=l/g;}
return {trace,lastMatrix,num,den}
```
