# Prime 13 first excludes a recurrent 11-wheel word at 37 vertices

The [11-wheel recurrent core](https://github.com/eliottcassidy2000/math/blob/715a3c18e8f7a7132d09f9f4f73abed1ec63495c/research/littlewood-gilbreath-wheel1155-recurrent-core-and-transient-obstruction.md) has 83,232 states. Its known first prime-13 witness was at most 42 vertices, while the original 35-vertex obstructions were transient. The exact first *internal* exclusion has **37 candidate vertices**, or 35 signed comparisons. There are **12 signed words**, paired by sign reversal, and three classes if literal word reversal is used as well. This is the unit absolute half-gap difference branch only. The [deterministic inverse theorem of Chase, Hunter and Tao](https://arxiv.org/abs/2607.08712) for Gilbreath needs far broader shallow patterns and actual-prime controls.

A state is an ordered pair (a,b) of units modulo 1155. A sign s sends it to (b,2b−a+2s) when the result is a unit. The first sign may be fixed positive without loss, since negating all residues interchanges every sign while preserving the unique largest component. Here 1 means +2 acceleration and 0 means −2.

| First sign positive | Unique internal starting state | Terminal state |
|---|---|---|
| `10000000101010101010101011111110001` | (848,859) | (983,992) |
| `10001111110001111010101010101010101` | (992,983) | (883,884) |
| `10001111111010101010101010100000001` | (992,983) | (859,848) |
| `10101010101010101011110001111110001` | (884,883) | (983,992) |
| `11010101011111100111000010100001000` | (236,233) | (373,368) |
| `11101111010111100011000000101010100` | (787,782) | (922,919) |

Directly on the 13-wheel none of the 144 nonzero initial pairs survives any listed word. The admissible pair counts mod 17 are 25,23,25,23,35,35 in table order, and mod 19 are 42,36,42,36,48,48. The affine blocking bound gives automatic existence at every prime p≥23, since 37<2p−1. This isolates 13 in each exclusion and does not imply realization as consecutive primes.

## Meet in the middle without losing phase

Split a sign word at a shared ordered pair. Each local factor keeps the entire set of terminal states for the left word and initial states for the right word. Intersect these two sets **at the same marked seam**. Nonempty intersections at every factor 3,5,7,11 are equivalent by CRT to admissibility through 11. Empty intersection at 13 is the desired rejection. Reversing the tape swaps the entries in each state and reverses the sign word without flipping the signs: the equation x_(i+2)−2x_(i+1)+x_i=2s_i is invariant under reversing its three inputs. This permits the same forward enumerator on both halves.

Once 13 rejects, recover actual shared state pairs via CRT on the four nonempty intersections. Propagate each backwards along the left word and forwards along the right. A path is internal precisely when both endpoints belong to the maximal component; leaving and later returning would contradict the SCC decomposition. Merely testing membership at the midpoint would not suffice.

| Candidate vertices | Normalized sign words passing 1155 | Rejected by 13 | Internal rejections |
|---|---:|---:|---:|
|35|1,089,697|2|0|
|36|1,446,926|4|0|
|37|1,912,117|14|6|

These are counts of distinct sign words with initial sign positive, not counts of named mod-3 words or a distribution on phases. No rejection below 35 is possible by the [original full phase census](https://github.com/eliottcassidy2000/math/blob/930299e7f3602ccb0f025fd83e0e6656a02ebff8/research/littlewood-gilbreath-wheel13-first-exclusion-35.md). All six listed witnesses have precisely one internal phase pair, even though they may have other phases with transient endpoints.

## Exact replay

```js
function make(W){function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}const U=Array.from({length:W},(_,i)=>i).filter(i=>gcd(i,W)===1), n=U.length,N=n*n;
const I=new Int32Array(W).fill(-1);U.forEach((x,i)=>I[x]=i);let E=new Int32Array(N*2).fill(-1),F=new Int32Array(N*2).fill(-1);const m=x=>(x%W+W)%W;
for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let e=0;e<2;e++){const z=(e?2:-2),i=a*n+b,c=I[m(2*U[b]-U[a]+z)],s=I[m(2*U[a]-U[b]+z)];if(c>=0)E[2*i+e]=b*n+c;if(s>=0)F[2*i+e]=s*n+a;}
const seen=new Uint8Array(N),order=[];for(let i=0;i<N;i++)if(!seen[i]){let s=[i];while(s.length){const x=s.pop();if(x<0){order.push(-1-x);continue;}if(seen[x])continue;seen[x]=1;s.push(-1-x);for(let e=0;e<2;e++){let y=E[2*x+e];if(y>=0&&!seen[y])s.push(y);}}}
const cid=new Int32Array(N).fill(-1),cc=[];
for(let j=N-1;j>=0;j--){const u=order[j];if(cid[u]>=0)continue;const c=[],k=cc.length,s=[u];cid[u]=k;while(s.length){const x=s.pop();c.push(x);for(let e=0;e<2;e++){let y=F[2*x+e];if(y>=0&&cid[y]<0){cid[y]=k;s.push(y);}}}cc.push(c);}
let hist={};for(const c of cc)hist[c.length]=(hist[c.length]??0)+1;
const major=cc.sort((a,b)=>b.length-a.length);
return {hist,E,cid,major,U};}
function mitm(cut,maxEdges,core){
 const P=[3,5,7,11,13], W=1155,N=480, id=core.cid[core.major[0][0]], m=(x,p)=>(x%p+p)%p;
 const U=Array.from({length:W},(_,i)=>i).filter(i=>P.slice(0,4).every(p=>i%p)),ind=new Int16Array(W).fill(-1);U.forEach((x,i)=>ind[x]=i);
 const cr=P.slice(0,4).map(p=>{const a=W/p;for(let x=1;x<p;x++)if(a*x%p===1)return a*x;});
 const next=P.map(p=>Array.from({length:p*p},(_,i)=>[0,1].map(t=>{const a=i/p|0,b=i%p,c=m(2*b-a+(t?2:-2),p);return c?p*b+c:-1;})));
 const starts=P.map(p=>Array.from({length:p*p},(_,i)=>i).filter(i=>(i%p)&&(i/p|0)));
 const ord=[0,1,2,3,4],cache=starts.map(S=>new Map());
 function step(i,S,t){const key=S.join(",")+":"+t;const known=cache[i].get(key);if(known!==undefined)return known;
  const T=S.map(x=>next[i][x][t]).filter(y=>y>=0).sort((a,b)=>a-b);
  if(cache[i].size<50000)cache[i].set(key,T);return T;}
 function mask(S,p,reverse){const a=new Uint32Array(Math.ceil(p*p/32));for(let x of S){if(reverse)x=x%p*p+(x/p|0);a[x>>>5]|=(1<<(x&31));}return a;}
 function enumWords(L,force,reverse){
  const out=[];
  function dfs(d,S,w){if(d===L){out.push({w:reverse?w.split("").reverse().join(""):w,s:S.map((a,i)=>mask(a,P[i],reverse))});return;}
   for(let t=0;t<2;t++){if(force&&d===0&&!t)continue;
    const A=[];let good=true;
    for(const i of ord){A[i]=step(i,S[i],t);if(i<4&&!A[i].length){good=false;break;}}
    if(good)dfs(d+1,A,w+t);
   }
  }dfs(0,starts,"");return out;
 }
 function overlap(a,b){for(let i=0;i<a.length;i++)if(a[i]&b[i])return true;return false;}
 function positions(a,b){const z=[];for(let i=0;i<a.length;i++){let x=a[i]&b[i];while(x){let y=x&-x;z.push(32*i+31-Math.clz32(y));x^=y;}}return z;}
 function witness(L,R){const A=L.s.slice(0,4).map((a,i)=>positions(a,R.s[i]));let ret=[];
  function loop(i,xx,yy){if(i<4){const p=P[i];for(const q of A[i])loop(i+1,xx+cr[i]*(q/p|0),yy+cr[i]*(q%p));return;}
   let x=xx%W,y=yy%W;if(core.cid[ind[x]*N+ind[y]]!==id)return;
   let a=x,b=y,c=x,d=y;
   for(let j=L.w.length-1;j>=0;j--){const z=m(2*a-b+(+L.w[j]?2:-2),W);b=a;a=z;}
   if(core.cid[ind[a]*N+ind[b]]!==id)return;
   for(const t of R.w){const z=m(2*d-c+(+t?2:-2),W);c=d;d=z;}
   if(core.cid[ind[c]*N+ind[d]]===id)ret.push([a,b,c,d]);}
  loop(0,0,0);return ret;
 }
 const L=enumWords(cut,true,false), out=[];
 for(let e=Math.max(33,cut+1);e<=maxEdges;e++){
  const R=enumWords(e-cut,false,true);let rejected=0, accepted=0, hits=[];
  for(const u of L)for(const z of R){const a=u.s,b=z.s;
   if(!overlap(a[0],b[0])||!overlap(a[1],b[1])||!overlap(a[2],b[2])||!overlap(a[3],b[3]))continue;
   accepted++;if(overlap(a[4],b[4]))continue;rejected++;
   const w=witness(u,z);if(w.length)hits.push([u.w+z.w,w]);
  }
  out.push([e,L.length,R.length,accepted,rejected,hits]);if(hits.length)break;
 }return out;
}
const core = make(1155);
for (const cut of [17,18])
 for (const [e,l,r,good,bad,examples] of mitm(cut,35,core))
  console.log(e+2,good,bad,examples);
```
