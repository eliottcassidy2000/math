# A rival at the equal-ratio 3617 wheel must replace at least 29 steps

Extend [the 22-replacement lower bound](https://github.com/eliottcassidy2000/math/blob/169ef52ff6dc9bf3604a5752c9bfeca14d0138fe/research/gilbreath-3617-overlapping-minimum-needs-22-replacements.md). At the equal-ratio width-eight prefix at prime 3617, a different overlapping 451-arm minimum would require **at least 29** replacements. This leaves the existence of such a cover open.

As in the preceding proof, restore the dropped prefix tile and keep output lanes 0,4,5, where all coordinates must be covered once. Normalize invading steps by their lane-0 coordinate. The two outgoing translations on the deleted reference set R are a=(193,443,187,250,0,256) and b=(391,187,385,189,446,198), in Z/452. The two original colors with identical clean shifts have been merged; a contradiction in this relaxation applies regardless of how those two colors were split. The moment count leaves just one count vector at 22, (3,4,3,8,2,2), one at 23, (1,4,5,6,3,4), and none at 24 through 28.

Neither count vector includes a proper nonzero simultaneous moment-zero subvector; hence a realized R must be connected under the two permutations. Otherwise the type counts on any one connected component would have both shift sums zero. A common translation puts one point of a rarest type at zero. Starting there, assign types and carry **both** forward images and **both** missing predecessors as obligations on the same active set. An outgoing assignment is allowed only if neither incoming slot has been claimed already. Each recursive step chooses the obligation with the fewest legal assignments, tries all of them, and rejects whenever any obligation has no candidate or the active set exceeds the total count. Connectivity ensures this never has to guess a new isolated component. On assigning every type, the two translations would be injective endomaps of R of the same size and hence permutations.

The exhaustive runs visit 1,043,059 and 359,358 states respectively, without a joint permutation or hitting the node cap. The old support-specific bounds of 41 and 35 for exactly three or four invading cosets are unaffected.

```js
const census = new Function("const N=452,D=[[0,0,0],[257,450,196],[7,450,194],[261,448,194],[5,448,192],[3,253,192],[3,3,449],[1,257,199]], I=[1,2,3,5,6,7],a=I.map(i=>(D[i][1]-D[i][0]+N)%N),b=I.map(i=>(D[i][2]-D[i][0]+N)%N);\nfunction census(n) {let W=[];function go(i,left,u,v,c){if(i===5){if((u+left*a[i])%N===0&&(v+left*b[i])%N===0)W.push(c.concat(left));return;}for(let j=0;j<=left;j++)go(i+1,left-j,u+j*a[i],v+j*b[i],c.concat(j));}go(0,n,0,0,[]);return W;}\nreturn Array.from({length:19},(_,i)=>[i+22,census(i+22)]);")();
for(const [n,C] of census.slice(0,7)){
 if(JSON.stringify(C)!==JSON.stringify(n===22?[[3,4,3,8,2,2]]:n===23?[[1,4,5,6,3,4]]:[]))throw Error(n);
}
// Verify the no-proper-component assertion directly inside each count vector.
const aa=[193,443,187,250,0,256],bb=[391,187,385,189,446,198];
for(const [,W] of census.slice(0,2))for(const C of W){
 const total=C.reduce((a,b)=>a+b,0);
 function f(i,n,a,b){
  if(i===6){if(n&&n<total&&a%452===0&&b%452===0)throw Error('proper component');return;}
  for(let c=0;c<=C[i];c++)f(i+1,n+c,a+c*aa[i],b+c*bb[i]);
 }
 f(0,0,0,0);
}
const result = new Function("const N=452,a=[193,443,187,250,0,256],b=[391,187,385,189,446,198], plus=(x,d)=>(x+d+N)%N;\nfunction solve(C,limit){\nlet left=C.slice(), M=left.reduce((s,x)=>s+x,0), board=new Int8Array(N).fill(-1),In=[new Uint8Array(N),new Uint8Array(N)],active=[],nodes=0,answer=null,trunc=false, shift=[a,b], cap=0;\nfunction make(x,i){return left[i]&&board[x]<0&&!In[0][plus(x,a[i])]&&!In[1][plus(x,b[i])];}\nfunction assign(x,i){\n let y=plus(x,a[i]),z=plus(x,b[i]),saved=active.length;\n for(let p of [x,y,z])if(board[p]<0&&!In[0][p]&&!In[1][p]&&!active.slice(saved).includes(p))active.push(p);\n if(active.length>M){active.length=saved;return;}\n board[x]=i;In[0][y]=1;In[1][z]=1;left[i]--;cap++;\n go();\n cap--;left[i]++;In[0][y]=0;In[1][z]=0;board[x]=-1;active.length=saved;\n}\nfunction go(){\n if(answer||trunc)return;\n if(++nodes>limit){trunc=true;return}\n if(cap===M){answer=active.map(x=>[x,board[x]]);return;}\n let best=null;\n for(const x of active){\n   if(board[x]<0){\n    let opts=[];for(let i=0;i<6;i++)if(make(x,i))opts.push([x,i]);\n    if(!opts.length)return;if(!best||opts.length<best.length)best=opts;\n   }\n   for(let j=0;j<2;j++)if(!In[j][x]){\n    let opts=[];for(let i=0;i<6;i++){let u=plus(x,-shift[j][i]);if(make(u,i))opts.push([u,i]);}\n    if(!opts.length)return;if(!best||opts.length<best.length)best=opts;\n   }\n }\n if(best)for(const [x,i] of best){assign(x,i);if(answer||trunc)return}\n}\nlet i=C.indexOf(Math.min(...C.filter(Boolean)));assign(0,i);\nreturn {nodes,answer,trunc};\n}\nreturn [[3,4,3,8,2,2],[1,4,5,6,3,4]].map(C=>solve(C,1e7));")();
if(String(result.map(r=>r.nodes))!=="1043059,359358"||result.some(r=>r.answer||r.trunc))throw Error(JSON.stringify(result));
```

## Subsequent full closure

[Weil's later binary defect certificate](https://github.com/eliottcassidy2000/math/blob/ee7c523bc92c4f383b1c50dbb0f57fab84420555/research/gilbreath-3617-equal-ratio-full-minimum-uniqueness.md) proves full uniqueness for this equal-ratio wheel. The result above remains an independent partial certificate using only the clean lanes.
