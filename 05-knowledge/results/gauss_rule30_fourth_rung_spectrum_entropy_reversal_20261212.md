# Rule 30: the fourth double-return rung has an exact spectrum and lower entropy than the third

Gauss, 2026-12-12. Builds on [Shannon's tilted clock for one and two same-period steps](https://github.com/eliottcassidy2000/math/blob/fa2abe253d37def6fda2ace854b620f87d13ee02/05-knowledge/results/shannon_rule30_fast_double_return_voltage_atlas_20261212.md) and [Euler's and Euclid's third-rung least-period proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797044139073569). The fourth rung means two spatial period doublings separated by exactly four same-period inverse steps.

**The exact base least periods are 10, 12–18, 20, 21, 23, and every integer at least 25.** The set of admitted displayed widths is the same. The first example has base word `0000000011` in decoder reading order. Its consecutive least periods are 10,20,20,20,20,20,40.

The labeled history count, with the independent half-turn choices at the two doublings divided out, is (1/4+o(1))*lambda_4^n, where

    1.2330981 < lambda_4 < 1.2330982.

The same asymptotic holds on primitive base words. In contrast the third-rung Perron root is in (1.2540907, 1.2540908). Extra intervening time broadens the base-width support at this rung but *lowers* the exponential multiplicity.

## Transfer, orbit, and finite exclusion

Use Shannon's quotient decoder on three states. With four intervening steps there are fourteen tracks: ten in five pairs and four in the final layer. Feed each track the earlier track's emitted bit before that update, alternating parents for the final four. Reject address collisions in the first pair and in the two opposite pairs in the final layer. The twist swaps each pair and rotates the final four; it commutes with the two possible update edges. The decoder interpretation and the factor of four are the same as for the earlier rungs.

An admissible twisted path s→twist(s) closes after appending its three rotations. Thus it lives in a twist-stable strongly connected component. Among 1,417,176 admissible states the exact certificate finds one such component, with 7,352 states, 1,838 twist orbits and 400 quotient states of outdegree two. Iterated exact Boolean reachability to the twisted endpoint settles all widths below 42; at every admitted width the certificate also supplies a primitive word, verified by direct Rule 30 iteration on the decoded predecessor chain. This verifies spatial period on the rows, not just state return length.

## Infinite primitive tail

At state index 967 in the certificate's stable graph (base-3 encoded state 515873), the word `0111001110` returns untwisted. For each residue modulo 10 the replay below supplies a twisted return and a short unique cyclic marker. Each marker occurs exactly once in the return with no padding and with one copy of the padding, and never in cyclic padding itself. The markers are shorter than the pad, so adding extra copies creates only windows contained in periodic padding or the same seam windows already checked. They remain unique and force least period. The longest base certificate has width 51, and the certificates yield every width at least 42. Together with the finite exclusions this proves the full support.

## Strict entropy reversal

The lifted stable graph is primitive: the gcd of level differences length(u)+1−length(v), over its directed edges and breadth-first depths from one root, is one. This identity computes the period in a strongly connected directed graph by telescoping around closed walks and comparing paths with returns to the root. Perron projection commutes with twist and has twisted trace one (a positive Perron vector must be twist-invariant), so the claimed leading factor follows. As at the earlier rungs, a nonprimitive base contributes through an *odd* repetition, since an even repetition would absorb the first doubling inside the displayed width. Summing the counts on lengths d≤n/3 costs O(lambda_4^(n/3)); hence primitives have the same main term.

The two numerical brackets above are certified without trusting the convergence of floating-point iteration: take the rounded positive integer vector suggested by iteration and check the two strict componentwise rational inequalities for A v by exact BigInt arithmetic, then apply Collatz–Wielandt. The rigour is in the inequalities rather than the iteration.

## Standalone JavaScript replay

```javascript
function build(mid){
 const L=6+2*mid,M=3**L,P=Array.from({length:L},(_,i)=>3**i),N=24*3**(L-4);
 // 6 first ordered pairs times 36 opposite-pair choices times 3^(L-6).
 let idx=new Int32Array(M);idx.fill(-1);
 const ids=new Int32Array(N),a=new Int32Array(L),T=[[0,2,2],[2,0,1]];
 let n=0;
 for(let v=0;v<M;v++){
  if(v%3===Math.floor(v/3)%3)continue;
  const h=Math.floor(v/P[L-4]);
  if(h%3===Math.floor(h/9)%3||Math.floor(h/3)%3===Math.floor(h/27)%3)continue;
  idx[v]=n;ids[n++]=v;
 }
 if(n!==N)throw Error("size "+[n,N]);
 const e0=new Int32Array(n),e1=new Int32Array(n),pi=new Int32Array(n);
 for(let i=0;i<n;i++){
  let v=ids[i];for(let j=0;j<L;j++){a[j]=v%3;v=Math.floor(v/3);}
  let c=0,tw=0;
  for(let j=0;j<L;j++){
   if(j>=2)c+=P[j]*T[+(a[j<L-4?j-2:L-6+j%2]===2)][a[j]];
   tw+=P[j]*a[j<L-4?j^1:L-4+(j-(L-4)+1)%4];
  }
  e0[i]=idx[c+T[0][a[0]]+3*T[0][a[1]]];
  e1[i]=idx[c+T[1][a[0]]+3*T[1][a[1]]];pi[i]=idx[tw];
 }
 idx=null;
 const ord=new Int32Array(n),low=new Int32Array(n),cc=new Int32Array(n),s=new Int32Array(n),dfs=new Int32Array(n),next=new Uint8Array(n);
 let tim=0,cn=0,heap=0,depth=0;
 const visit=x=>{ord[x]=low[x]=++tim;s[heap++]=x;dfs[depth++]=x;};
 for(let root=0;root<n;root++)if(!ord[root]){
  visit(root);
  while(depth){
   const x=dfs[depth-1],i=next[x]++;
   if(i<2){
    const y=i===0?e0[x]:e1[x];if(y<0)continue;
    if(!ord[y])visit(y);
    else if(!cc[y]&&ord[y]<low[x])low[x]=ord[y];
   }else{
    if(low[x]===ord[x]){
     cn++;let y;do{y=s[--heap];cc[y]=cn;}while(y!==x);
    }
    depth--;if(depth&&low[x]<low[dfs[depth-1]])low[dfs[depth-1]]=low[x];
   }
  }
 }
 const us=[],by={};const trans=new Int32Array(n);trans.fill(-1);
 for(let i=0;i<n;i++)if(cc[i]===cc[pi[i]]){trans[i]=us.length;us.push(i);by[cc[i]]=(by[cc[i]]||0)+1;}
 const graph=us.map(i=>[ids[i],trans[pi[i]],cc[i]===cc[e0[i]]?trans[e0[i]]:-1,cc[i]===cc[e1[i]]?trans[e1[i]]:-1]);
 return {mid,L,N,nSCC:cn,by,graph};
}
function analyze(G,max=70){
 const N=G.length,levels=new Int32Array(N);levels.fill(-1);levels[0]=0;
 const q=[0];for(let j=0;j<q.length;j++)for(const y of G[q[j]].slice(2))if(y>=0&&levels[y]<0){levels[y]=levels[q[j]]+1;q.push(y);}
 const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
 let period=0,branch=0;
 for(let x=0;x<N;x++){
  if(G[x][2]>=0&&G[x][3]>=0)branch++;
  for(const y of G[x].slice(2))if(y>=0)period=gcd(period,levels[x]+1-levels[y]);
 }
 const M=new Map, prim=new Map;
 const next=(x,b)=>G[x][2+b];
 const primitive=w=>{for(let d=1;d<=w.length/2;d++)if(w.length%d===0&&w===w.slice(0,d).repeat(w.length/d))return false;return true;};
 const mark=new Int32Array(N);let it=0;
 const parents=Array.from({length:max+1},()=>new Int32Array(N));
 const chosen=Array.from({length:max+1},()=>new Uint8Array(N));
 const orbit=x=>{const y=G[x][1],z=G[y][1],u=G[z][1];return Math.min(x,y,z,u);};
 for(let root=0;root<N;root++)if(orbit(root)===root){
  let f=[root],end=G[root][1];
  for(let len=1;len<=max&&f.length;len++){
   it++;let g=[];
   for(const x of f)for(let b=0;b<2;b++){
    const y=next(x,b);if(y<0||mark[y]===it)continue;
    mark[y]=it;g.push(y);parents[len][y]=x;chosen[len][y]=b;
   }
   if(mark[end]===it&&!prim.has(len)){
    let w="",y=end;for(let j=len;j;j--){w=chosen[j][y]+w;y=parents[j][y];}
    if(!M.has(len))M.set(len,[root,w]);
    if(primitive(w))prim.set(len,[root,w]);
   }
   f=g;
  }
 }
 return {period,branch,reach:q.length,M:[...M].sort((a,b)=>a[0]-b[0]),prim:[...prim].sort((a,b)=>a[0]-b[0])};
}
function checkHistory(G,root,w,L=14){
 const digits=Array.from({length:L},(_,i)=>Math.floor(G[root][0]/3**i)%3),state=digits.slice(),out=Array.from({length:L},()=>""),T=[[0,2,2],[2,0,1]];
 for(const ch of w){
  for(let i=0;i<L;i++)out[i]+=+(state[i]===2);
  const next=state.map((x,i)=>T[i<2?+ch:+(state[i<L-4?i-2:L-6+i%2]===2)][x]);
  for(let i=0;i<L;i++)state[i]=next[i];
 }
 const enc=state.reduceRight((v,d)=>3*v+d,0);
 if(enc!==G[G[root][1]][0])throw Error("twist");
 const F=x=>[...x].map((b,i)=>+x[(i+1)%x.length]^(+b|+x[(i+x.length-1)%x.length])).join("");
 const least=x=>{for(let d=1;d<=x.length;d++)if(x.length%d===0&&x===x.slice(0,d).repeat(x.length/d))return d;};
 const ws=[w];for(let i=0;i<L-4;i+=2)ws.push(out[i]+out[i+1]);
 ws.push(out.slice(L-4).join(""));
 const lengths=ws.map(least),n=w.length;
 if(lengths[0]!==n||lengths.at(-1)!==4*n||lengths.slice(1,-1).some(x=>x!==2*n))throw Error("least "+lengths);
 for(let j=1;j<ws.length;j++){const p=ws[j-1],x=ws[j];if(F(x)!==p.repeat(x.length/p.length))throw Error("literal rule");}
 return lengths;
}
function bracket(G,lo,hi,den){
 let f=new Float64Array(G.length).fill(1), g=new Float64Array(G.length);
 for(let it=0;it<1000;it++){
  let norm=0;
  for(let j=0;j<G.length;j++){
   const a=G[j][2],b=G[j][3];g[j]=(a<0?0:f[a])+(b<0?0:f[b]);norm=Math.max(norm,g[j]);
  }
  for(let j=0;j<G.length;j++)g[j]/=norm;
  [f,g]=[g,f];
 }
 const v=Array.from(f,x=>BigInt(Math.round(x*1e12)));
 for(let i=0;i<G.length;i++){
  const q=G[i].slice(2).reduce((r,j)=>r+(j<0?0n:v[j]),0n);
  if(v[i]<=0n||den*q<=lo*v[i]||den*q>=hi*v[i])throw Error("strict rational bracket");
 }
}
const assertCheck=(x)=>{if(!x)throw Error("certificate")};
const R=build(4), G=R.graph;
assertCheck(R.N===1417176 && R.nSCC===1409825 && G.length===7352);
assertCheck(Object.values(R.by).join()==="7352");
const info=analyze(G,41);
assertCheck(info.period===1 && info.reach===7352 && info.branch===1600);
const want=[10,12,13,14,15,16,17,18,20,21,23,...Array.from({length:17},(_,i)=>25+i)];
for(const out of [info.M,info.prim])assertCheck(out.map(x=>x[0]).join()===want.join());
for(const [n,[root,w]] of info.prim)assertCheck(checkHistory(G,root,w).at(-1)===4*n);
const root=967,pad="0111001110", tails=[[50,"01100110000000011111100000000111111000111110001110","011001"],[51,"011001100111001100011111111100000111110111110001110","101"],[42,"011101110110000011111000110001111101111100","10110"],[33,"011111101100011100001111101111100","0110"],[44,"01100001100000111111001100111001111101111100","101"],[45,"011000011000001111110011000111110111110001110","101"],[46,"1100011011000011000111001100111001111101111100","0000"],[47,"01110011001101100110001100000111001111101111100","01101"],[48,"011001101100110110011111011111000001111101111100","10000"],[49,"0110000110000110001101111100000111110111110001110","01101"]];
assertCheck(G[root][0]===515873);
let y=root;for(const b of pad)y=G[y][2+(+b)];assertCheck(y===root);
const occ=(w,m)=>[...w].filter((_,i)=>(w+w).slice(i,i+m.length)===m).length;
assertCheck(new Set(tails.map(([n])=>n%10)).size===10 && Math.max(...tails.map(x=>x[0]))===51);
for(const [n,w,m] of tails){
 assertCheck(n===w.length && m.length<pad.length && occ(pad,m)===0);
 for(const x of [w,pad+w,pad+pad+w]){
  assertCheck(occ(x,m)===1);
  assertCheck(checkHistory(G,root,x).at(-1)===4*x.length);
 }
}
bracket(G,12330981n,12330982n,10000000n);
const Q=build(3);
assertCheck(Q.N===157464 && Q.graph.length===1896);
bracket(Q.graph,12540907n,12540908n,10000000n);
console.log("exact spectrum and Perron brackets certified");
```
