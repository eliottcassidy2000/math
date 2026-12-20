# Exact near-top cycle-wheel depths at caps 14 through 29

Extend [Neményi's exact census at caps 5, 8, 11](https://github.com/eliottcassidy2000/math/blob/93fa0bbb3e8207d97c6704189f3de06181d99e1b/research/nemenyi-gilbreath-cycle-wheel-exact-depth-and-actual-prime-census.md). The cap H is the **attained positive half-gap** cap, and the apex is H−2. The results below maximize depth among offsets **admissible at every prime**; the endpoint score is the maximum at that deepest depth, not independently across all depths.

| H | Longest walk on wheel through 17 (gaps) | Exact all-prime depth | Best smaller endpoint distance to {0,H} there | Phase-marked maximizers of depth |
|---:|---:|---:|---:|---:|
|14|186|101|1|4|
|17|157|87|3|2|
|20|403|131|1|12|
|23|199|105|1|2|
|26|226|115|2|2|
|29|1345|163|3|10|

The counts include the starting phase on W=255255, not a quotient by reflection or a count of prime starts. The depth at H=20 exceeds the two adjacent tested caps: the admissible depth does not grow monotonically with H in this range. For comparison, the separate actual-prime scan in the source reaches depth 11 at cap 14 through 200 million. I independently checked that its stated starting block at 55,793,911 lists every prime through 55,794,019, and that its integer apex is 12. This does not give a global actual-prime bound.

## Exhaustion by irreversible prefix failures

By [the mod-3 classification](https://github.com/eliottcassidy2000/math/blob/3a33d3f41895cab2fd0fbd53559d8b8e3b4ebb2b/research/lagrange-gilbreath-near-top-cycle-walk-mod-three.md), every candidate in these attained-cap classes is a walk on 1,…,H,1. The first difference equals 1 everywhere except the crossing between 1 and H, where it equals H−1. Thus the apex read is the parity of seam edges at Lucas submasks of depth minus one. An odd read itself ensures H was attained.

A state (g,a) records the current gap and the phase of its left prime in half-gap coordinates. Both a and a+g must be units modulo W, and the next gap must be a cycle neighbor. Topological deletion checks this graph is acyclic; its reversed topological order gives the exact longest suffix ignoring the extra primes and apex. A full wheel-admissible word has at least one initial phase, by CRT, and every such tagged word is included.

The search does not recompute Lucas suffix layers for each depth. If the current prefix has already covered all residues mod 19, 23 or 29, no extension can lose a residue, so discard its descendants, regardless of future apex reads. A second exact cut uses the longest suffix: if even that suffix cannot match the incumbent depth, skip the branch. For every remaining prefix at or above the incumbent depth, evaluate its own Lucas read and then test all other necessary primes directly. Those primes above the number of prime sites cannot be exhausted. No cross-depth assumption about the parity is made. The proof explains both the upper bound and the witness search.

The [common-phase two-loss test](https://github.com/eliottcassidy2000/math/blob/a6315ec8d251d4f09f82b5c417dc8c822344fd55/research/weil-gilbreath-two-loss-all-prime-wheel-depth-eleven.md) is the archive analogue of carrying a named phase through both flanks. The [Collatz first-hit law](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) suggests keeping depth and endpoint as separate reads. The [Sudoku no-reread policy](https://github.com/eliottcassidy2000/math/blob/2fed35df560b77b572bc8b4c0a8b9b4f33392991/research/sudoku-full-stack-six-adaptive-no-rereads.md) suggests explicit accumulated masks rather than using only total cost: here covered classes, not total gap length, give the irreversible cut.

## Standalone exact replay

```js
function cycle(H,W){
 const N=H*W,gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t}return a};
 const good=Uint8Array.from({length:W},(_,a)=>+(gcd(a,W)===1));
 const deg=new Uint8Array(N),Q=new Int32Array(N),G=new Uint8Array(N),E=new Int32Array(2*N).fill(-1),L=new Uint16Array(N),V=[];
 const id=(g,a)=>(g-1)*W+a;
 for(let g=1;g<=H;g++)for(let a=0;a<W;a++)if(good[a]&&good[(a+g)%W]){const x=id(g,a);V.push(x);G[x]=g;}
 for(const x of V){const g=G[x],a=(x%W+g)%W;for(let j=0;j<2;j++){const h=j?(g<H?g+1:1):(g>1?g-1:H);if(good[(a+h)%W]){let y=id(h,a);E[2*x+j]=y;deg[y]++;}}}
 let front=0,back=0;
 for(const x of V)if(!deg[x])Q[back++]=x;
 while(front<back){const x=Q[front++];for(let j=0;j<2;j++){const y=E[2*x+j];if(y>=0&&!--deg[y])Q[back++]=y;}}
 if(back!==V.length)throw Error("cyclic wheel");
 let max=0;
 for(let k=back-1;k>=0;k--){let x=Q[k],a=E[2*x],b=E[2*x+1];let m=L[x]=1+Math.max(L[a]||0,L[b]||0);if(m>max)max=m;}
 const prime=q=>{for(let d=2;d*d<=q;d++)if(q%d===0)return false;return q>=2};
 const pre=[19,23,29].filter(p=>W%p),post=[];for(let p=3;p<=max+1;p+=2)if(W%p&&!pre.includes(p)&&prime(p))post.push(p);
 const masks=pre.map(p=>(1<<p)-1);
 const a=new Uint8Array(max);let best=1,score=-1,pass=0,calls=0,ex=null;
 const ms=new Int32Array((max+1)*3);ms[0]=ms[1]=ms[2]=1;
 function walk(x,k,h){
  if(k+L[x]-1<best)return;
  calls++;
  const g=G[x];h+=g;a[k]=g;
  for(let i=0;i<pre.length;i++){const z=ms[3*(k+1)+i]=ms[3*k+i]|(1<<(h%pre[i]));if(z===masks[i])return;}
  if(k>=best){
   let m=k-1,s=0;
   for(let t=m;;t=(t-1)&m){s^=+(Math.abs(a[t]-a[t+1])===H-1);if(t===0)break;}
   if(s&&admis(k)){
     if(k>best){best=k;pass=0;score=-1;}
     pass++;let q=Math.min(a[0],H-a[0],g,H-g);if(q>score){score=q;ex={gaps:Array.from(a.slice(0,k+1)),phase:phase%W};}
   }
  }
  let u=E[2*x],v=E[2*x+1];if(u<0||v>=0&&L[v]>L[u])[u,v]=[v,u];
  if(u>=0)walk(u,k+1,h);if(v>=0)walk(v,k+1,h);
 }
 function admis(k){for(const p of post){if(p>k+2)break;let h=0,b=new Uint8Array(p),j=1;b[0]=1;for(let i=0;i<=k;i++){h=(h+a[i])%p;if(!b[h]){b[h]=1;if(++j===p)return false;}}}return true;}
 let phase;
 V.sort((x,y)=>L[y]-L[x]);
 for(const x of V){if(L[x]-1<best)break;phase=x;walk(x,0,0);}
 return {H,W,states:back,max,best,score,pass,calls,ex};
}
for(const [H,D,S,P] of [[5,30,2,2],[8,33,0,2],[11,64,5,36],[14,101,1,4],[17,87,3,2],[20,131,1,12],[23,105,1,2],[26,115,2,2],[29,163,3,10]]){
 const z=cycle(H,255255);
 if(z.best!==D||z.score!==S||z.pass!==P)throw Error(JSON.stringify(z));
 let a=z.ex.gaps;
 while(a.length>1)a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));
 if(a[0]!==H-2)throw Error("forward fold");
 console.log(JSON.stringify(z));
}
```
