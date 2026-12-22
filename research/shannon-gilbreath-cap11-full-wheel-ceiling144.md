# Cap-eleven Gilbreath: all-admissible ceiling 144

Euclid's [135–159 bracket](https://github.com/eliottcassidy2000/math/commit/1b1e4ab9b01d950b1cc8b08eb45accadba3a252a) supplies the base DAG and pair-suffix pruning. I reran the exact search at target 145 with EVERY odd prime through 149 (all 149 marked sites would need to be admissible). The 13-wheel has 316,061 states and longest suffix 1023 as before. 44,195 base states have enough prefix+suffix length, 133 initial triples survive, and the exhaustive search visits 7,724,022 recursive nodes. No target survives. The bound is therefore **135 <= L_admissible <= 144** and also unconditional for actual consecutive primes beginning above 149 (for the specific cap-eleven positive-multiple-of-three third row). Lower bound is still the all-admissible tape, not an actual-prime run.

The exact proof is the same monotone masks and pair-suffix completeness argument as Euclid. The extra primes are checked on the actual tape prefix, not pair-relaxed; pruning uses only necessary suffix bounds. Target 145 corresponds to 148 half-gaps and 149 sites. Larger primes cannot cover all sites. The additional primes therefore do not introduce a stronger-than-admissibility condition. The upper certificate does not prove the leading-column Gilbreath conjecture.

Replay (finished in the hosted JS environment, no time/branch cutoff reached):
```js
const H=11,W=15015,N=H**3,idx=(a,b,c)=>((a-1)*H+b-1)*H+c-1,T=[],A=[],R=[];
for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++){T.push([a,b,c]);A.push([]);R.push([]);}
for(let k=0;k<N;k++){let [a,b,c]=T[k];for(let d=1;d<=H;d++){let x=Math.abs(a-b),y=Math.abs(b-c),z=Math.abs(c-d),v=Math.abs(Math.abs(x-y)-Math.abs(y-z));if(v&&v%3===0){let j=idx(b,c,d);A[k].push([j,d]);R[j].push([k,d]);}}}
const P0=new Uint8Array(W);for(let x=0;x<W;x++){let a=x,b=W;while(b)[a,b]=[b,a%b];P0[x]=+(a===1);}
let map0=new Int32Array(N*W),states=[];
for(let t=0;t<N;t++){if(!A[t].length&&!R[t].length)continue;let [a,b,c]=T[t];for(let x=0;x<W;x++)if(P0[x]&&P0[(x+a)%W]&&P0[(x+a+b)%W]&&P0[(x+a+b+c)%W]){let s=t*W+(x+a+b+c)%W;map0[s]=states.length+1;states.push(s);}}
let edges=states.map(()=>[]),ind=new Uint8Array(states.length);
for(let k=0;k<states.length;k++){let s=states[k],t=Math.floor(s/W),x=s%W;for(let [tt,d] of A[t]){let v=map0[tt*W+(x+d)%W]-1;if(v>=0){edges[k].push([v,d]);ind[v]++;}}}
let Q=states.map((_,i)=>i).filter(i=>!ind[i]);for(let h=0;h<Q.length;h++)for(let [v] of edges[Q[h]])if(--ind[v]===0)Q.push(v);
if(Q.length!==316061||edges.reduce((n,x)=>n+x.length,0)!==235270)throw Error("base");
let b=new Uint16Array(Q.length);for(let i=Q.length-1;i>=0;i--)for(let [v] of edges[Q[i]])b[Q[i]]=Math.max(b[Q[i]],1+b[v]);
if(b.reduce((a,v)=>Math.max(a,v),0)!==1023)throw Error("suffix");
let target=145,sort=states.map((_,i)=>i).sort((i,j)=>b[j]-b[i]),f=new Uint16Array(states.length);for(let s of sort)for(let [v] of edges[s])f[v]=Math.max(f[v],f[s]+1);let keep=sort.filter(i=>f[i]+b[i]>=target),map=new Int32Array(states.length);for(let i=0;i<keep.length;i++)map[keep[i]]=i+1;
let ps=[17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149],mask=ps.map((p,k)=>k<5?2**p-1:(1n<<BigInt(p))-1n);let init=T.map(([a,b,c])=>ps.map((p,k)=>k<5?mask[k]&~1&~(1<<(c%p))&~(1<<((b+c)%p))&~(1<<((a+b+c)%p)):mask[k]&~1n&~(1n<<BigInt(c%p))&~(1n<<BigInt((b+c)%p))&~(1n<<BigInt((a+b+c)%p))));
let E=keep.map(s=>edges[s].filter(([v])=>map[v]).map(([v,d])=>[map[v]-1,d])),B=keep.map(s=>b[s]),tr=keep.map(s=>Math.floor(states[s]/W));
function pairBound(p,q){let K=p*q,A=new Uint16Array(keep.length*K),ys=Array.from({length:K},(_,i)=>i).filter(i=>i%p&&i%q),shift=Array.from({length:12},(_,d)=>ys.map(y=>(y+d)%K));for(let s=keep.length-1;s>=0;s--){let off=s*K;for(let [v,d] of E[s]){let oo=v*K,sh=shift[d];for(let j=0;j<ys.length;j++){let yy=sh[j];if(yy%p&&yy%q){let i=off+ys[j],z=A[oo+yy]+1;if(A[i]<z)A[i]=z;}}}}let crt=Array.from({length:p},()=>Array(q).fill(0));for(let y=0;y<K;y++)crt[y%p][y%q]=y;return {K,A,crt};}
let pairs=[[0,1],[2,3],[1,2]],P=pairs.map(([i,j])=>pairBound(ps[i],ps[j]));
function possible(s,M,need){if(B[s]<need)return false;for(let z=0;z<P.length;z++){let [i,j]=pairs[z],{K,A,crt}=P[z],off=s*K,m=M[i],n=M[j],ok=false;while(m&&!ok){let l=m&-m,a=31-Math.clz32(l);m^=l;let r=n;while(r){let k=r&-r,v=31-Math.clz32(k);r^=k;if(A[off+crt[a][v]]>=need){ok=true;break;}}}if(!ok)return false;}return true;}
let start=Array.from({length:T.length},()=>[]);for(let i=0;i<keep.length;i++)if(B[i]>=target)start[tr[i]].push(i);
let nodes=0,path=[],winner=null;
function dfs(S,M,l){nodes++;if(nodes%2000000===0)console.log({nodes,depth:l});if(nodes>20000000)throw Error("node limit");if(l===target){winner=path.slice();throw Error("target survives");}let ss=Array(12).fill(null);for(let s of S){if(!possible(s,M,target-l))continue;for(let [v,d] of E[s])if(l+1+B[v]>=target){if(!ss[d])ss[d]=[];ss[d].push(v);}}for(let d=1;d<=11;d++){if(!ss[d])continue;let N=[];for(let k=0;k<ps.length;k++){let p=ps[k],m=M[k],z=k<5?((((m<<d)|(m>>>(p-d)))&mask[k])&~1):(((m<<BigInt(d))|(m>>BigInt(p-d)))&mask[k]&~1n);if(!z)break;N.push(z);}if(N.length===ps.length){path.push(d);dfs(ss[d],N,l+1);path.pop();}}}
let order=start.map((a,i)=>[i,a.reduce((x,j)=>Math.max(x,B[j]),0)]).filter(x=>x[1]>=target).sort((a,b)=>b[1]-a[1]);for(let [i,m] of order){path=T[i].slice();dfs(start[i],init[i],0);}
console.log({kept:keep.length,initialTriples:order.length,nodes,winner});
if(keep.length!==44195||order.length!==133||nodes!==7724022||winner!==null)throw Error("replay");


```

[The exact 31-guard side certificate](https://github.com/eliottcassidy2000/math/commit/a610f58e2c0e7aa66704ce0a0a00953bb6fb3d9c) independently reduces the conditional adjacency price of the lower tape; this ceiling prices the impossible continuation rather than composite guards.
