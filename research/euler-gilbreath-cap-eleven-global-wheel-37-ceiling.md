# Prime 37 lowers the global cap-eleven lane-zero ceiling to 141

The [global wheel through 31](https://github.com/eliottcassidy2000/math/commit/71febb6e678f3cbb430c8aa2d8b7fa1fc9ab2488) has exact vector (143,23,13). Adding 37 yields **(141,23,13)**, not the 140 on the prior incumbent. The new lane-zero witness is in segment [65578,67387] with omitted phases (4,3,27,28,35) at (19,23,29,31,37); an independent simple last-two-gap replay gives this segment and phase vector (141,14,8).

The same global branch-and-cut scans 22,1247,7263,3852,1362,377 segments at the base and five successive levels. Its seed 132 is justified also after adding 37: the old through-31 incumbent leaves 140 under omission 7 at 37 by the cited table. Lanes one and two have through-31 witnesses with 27 and 17 sites, so each misses at least one residue at 37 and keeps its maximum. For actual prime starts already handled through 31 use the prior argument. At 37 the next four primes are 41,43,47,53, so the first four half-gaps are (2,1,2,3). Their two third-row values are (0,0), excluding a transition at this start. Thus (141,23,13) is an unconditional prime upper bound, not an occurrence claim.

For the new incumbent alone, the best maxima after adding each prime individually are 140 at 41 (omission 4), 137 at 43 (omission 1), and 139 at 47 (omission 10). Prime 53 leaves 141 in phases 15,34,45. As before, these are local cut prices and do not bound the global refinements.

```js
function refine(H,extra){
const primes=[3,5,7,11,13,17], W=primes.reduce((z,p)=>z*p,1), K=H+1, S=3*K*K, Hmask=(1<<H)-1;
const ok=Uint8Array.from({length:W},(_,i)=>+primes.every(p=>i%p)), doub=new Uint8Array(2*W+1);doub.set(ok);doub.set(ok,W);doub[2*W]=ok[0];
const D=new Uint8Array(K**3);for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++)D[(a*K+b)*K+c]=Math.abs(Math.abs(a-b)-Math.abs(b-c));
const rowsA=Array.from({length:K},()=>new Uint16Array(S)),rowsB=Array.from({length:K},()=>new Uint16Array(S)),rowsY=Array.from({length:K},()=>new Uint8Array(S));
const best=[132,23,13],where=[],calls=Array(extra.length+1).fill(0),chosen=Array(extra.length+1).fill(0);
function cuts(g,l,r){let first=-1,last=-1,out=[];for(let i=l;i<=r;i++)if(g[i]){
 if(last>=0&&i-last>H){out.push([first,last]);first=i;}if(first<0)first=i;last=i;
}if(first>=0)out.push([first,last]);return out;}
function dp(g,l,r){
for(let i=0;i<K;i++){rowsA[i].fill(0);rowsB[i].fill(0);rowsY[i].fill(255);}
let b=[0,0,0],mask=0,L=new Uint16Array(r-l+1);
for(let i=l;i<=r;i++){L[i-l]=g[i]?mask:0;mask=((mask<<1)|g[i])&Hmask;}
for(let i=l;i<=r;i++){
 const k=i%K,a0=rowsA[k],b0=rowsB[k],y0=rowsY[k];a0.fill(0);b0.fill(0);y0.fill(255);
 for(let C=L[i-l];C;C&=C-1){let c=32-Math.clz32(C&-C),j=i-c,kj=j%K,A1=rowsA[kj],B1=rowsB[kj],Y1=rowsY[kj];
  for(let B=L[j-l];B;B&=B-1){let b1=32-Math.clz32(B&-B),k=j-b1,q0=3*(b1*K+c);
   for(let X=L[k-l];X;X&=X-1){let a=32-Math.clz32(X&-X),ab=a*K+b1,y=D[ab*K+c],m=y%3,key=3*ab+m,z=1+(Y1[key]===y?B1[key]:A1[key]),q=q0+m;
    if(z-1>b[m])b[m]=z-1;
    if(y0[q]===y){if(z>a0[q])a0[q]=z;}
    else if(z>a0[q]){b0[q]=a0[q];a0[q]=z;y0[q]=y;}
    else if(z>b0[q])b0[q]=z;
   }
  }
 }
}
return [b[0],23,13];
}
function dominated(b){return b.every((x,i)=>x<=best[i]);}
function search(g,l,r,off,b,phase){
 const depth=phase.length;if(dominated(b))return;chosen[depth]++;
 if(depth===extra.length){b.forEach((v,i)=>{if(v>best[i]){best[i]=v;where[i]=[off+l,off+r,phase];}});return;}
 const p=extra[depth],children=[];
 for(let a=0;a<p;a++){
  if(dominated(b))break;
  let x=g.slice(l,r+1),o=off+l,first=(a-o%p+p)%p;for(let i=first;i<x.length;i+=p)x[i]=0;
  for(let [L,R] of cuts(x,0,x.length-1)){
   if(R-L-3<=best[0])continue;
   const q=dp(x,L,R).map((v,i)=>Math.min(v,b[i]));calls[depth+1]++;
   if(!dominated(q))children.push([x,L,R,o,q,[...phase,a]]);
  }
 }
 children.sort((u,v)=>v[4][0]-u[4][0]);for(let C of children)search(...C);
}
const seg=cuts(doub,0,2*W).slice(1,-1).filter(([l,r])=>l<W).map(([l,r])=>{calls[0]++;return[doub,l,r,0,dp(doub,l,r),[]];}).sort((a,b)=>b[4][0]-a[4][0]);
for(const q of seg)search(...q);
return {H,extra,best,calls,chosen,where};
}

const r=refine(11,[19,23,29,31,37]);
if(r.best.join()!=="141,23,13"||r.calls.join()!=="22,1247,7263,3852,1362,377")throw Error(JSON.stringify(r));
console.log(r);
```
