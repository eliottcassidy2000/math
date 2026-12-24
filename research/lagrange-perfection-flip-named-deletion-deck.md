# Seven-site perfection flips cannot hide in six named deletion cards

This answers the [marked deletion follow-up](https://github.com/eliottcassidy2000/each-problem/commit/e2a35156cef9d1cd823630400b7846fb579c3626). If one directed-triangle reversal on a seven-vertex tournament changes perfection of the odd-cycle conflict graph while preserving the total Hamilton-path count, then at least two of the seven **named** vertex-deleted Hamilton counts change. The bound is attained.

Take out-neighbor bitmasks [98,44,17,69,11,28,54] on labels 0–6 and reverse 0→1→2→0. Both Hamilton totals are 153. The named deletion vectors are
```
before: 31 43 43 33 37 45 43
after:  37 33 43 33 37 45 43.
```
Before is perfect and after is imperfect. A different direct replay exhausting assignments with all deletions equal gives successive survival counts 37,888, 7,264, 6,208, 5,344, 5,152, 5,056, 5,056 for the seven checks; all 5,056 also preserve the full Hamilton total, but none changes perfection.

## Proof by normalized exhaustion

Relabel the reversed directed triangle to 0→1→2→0. The other 18 directions are arbitrary, giving exactly 262,144 normalized boards. At order 7 every longer odd cycle is universal in the conflict graph, and the complement of triangle conflict is triangle-free, so perfection is equivalent to bipartiteness of the disjointness graph of directed triangles. This is the [seven-site obstruction reduction](https://github.com/eliottcassidy2000/each-problem/commit/f23756e42a1935cf0a35dd77f68c7a35aa9ddfe2), including longer odd antiholes rather than filtering for C5. Count Hamilton paths by the terminal-vertex subset recurrence, and compare each named deletion individually.

There are 23,952 perfection-changing normalized boards. Of 3,024 also preserving the total, the histogram by number of matching deletion cards (0 through 7) is [144,576,1296,576,144,288,0,0]. These count normalized labelled inputs, not isomorphism classes.

```js
const run=()=>{
let E=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)if(j>2)E.push([i,j]);
const T=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)T.push([i,j,k,(1<<i)|(1<<j)|(1<<k)]);
const a=new Int32Array(7), b=new Int32Array(7), dp=new Int32Array(128*7);
const memo=new Int16Array(1<<15);memo.fill(-1);
function hp(adj,mask){
let key=-1;
if(mask!==127){key=0;for(let i=0;i<7;i++)if(mask>>i&1)for(let j=i+1;j<7;j++)if(mask>>j&1)key=(key<<1)|((adj[i]>>j)&1);
if(memo[key]>=0)return memo[key];}
 dp.fill(0);
 for(let w=mask;w;w&=w-1){const v=w&-w;dp[7*v+31-Math.clz32(v)]=1}

 for(let s=1;s<=mask;s++)if((s&mask)===s){
   for(let w=s;w;w&=w-1){const e=w&-w,i=31-Math.clz32(e),prev=s^e; if(!prev)continue;let v=0;
   for(let q=prev&~adj[i];q;q&=q-1)v+=dp[7*prev+31-Math.clz32(q&-q)];
   dp[7*s+i]=v;}
 }
 let sum=0;for(let w=mask;w;w&=w-1)sum+=dp[7*mask+31-Math.clz32(w&-w)];if(key>=0)memo[key]=sum;return sum;
}
function imperfect(A){
 const t=T.filter(([i,j,k])=>!!(A[i]&(1<<j))===!!(A[j]&(1<<k))&&!!(A[j]&(1<<k))===!!(A[k]&(1<<i)));
 const co=t.map(()=>-1);
 for(let u=0;u<t.length;u++)if(co[u]<0){
   co[u]=0;const q=[u];
   for(let r=0;r<q.length;r++)for(let v=0;v<t.length;v++)if(!(t[q[r]][3]&t[v][3])){
      if(co[v]===co[q[r]])return true;if(co[v]<0){co[v]=co[q[r]]^1;q.push(v)}
   }
 }return false;
}
const pass=Array(8).fill(0);let witness=null,near={}, changes=0, totalSame=0, best=-1, ex=null;
for(let id=0;id<1<<E.length;id++){
 a.fill(0);a[0]=2;a[1]=4;a[2]=1;
 for(let k=0;k<E.length;k++){const [i,j]=E[k];if(id>>k&1)a[i]|=1<<j;else a[j]|=1<<i;}
 b.set(a);b[0]^=6;b[1]^=5;b[2]^=3;
if(imperfect(a)===imperfect(b))continue;changes++;
 const h=hp(a,127),hh=hp(b,127);if(h!==hh)continue;totalSame++;
 const da=Array.from({length:7},(_,j)=>hp(a,127^(1<<j))),db=Array.from({length:7},(_,j)=>hp(b,127^(1<<j)));
 const same=da.filter((x,j)=>x===db[j]).length; near[same]=(near[same]||0)+1;
 if(same>best){best=same;ex={id,h,da,db,rows:[...a],before:imperfect(a)}}
}
return {changes,totalSame,best,ex,near}
};
console.log(run());
```

## Separate eight-site extremum

A 13-antihole **does** occur on eight sites, and no longer odd antihole built only from triangles can occur at that order. This is sharp one site after the unoriented 13-carrier on seven sites failed triangle orientation. Normalize the first disjoint pair to 012,345 and its two cyclic orientations as written. Grow an induced disjointness path, branching only on triangle directions consistent with every already assigned shared arc. Closing at the root requires intersecting every nonneighbor and odd cycle length. The search has 351,409 partial oriented paths. The normalized rooted oriented completion counts at lengths 5,7,9,11,13 are 180,2556,29052,33264,4680; larger lengths have none. These are rooted normalized oriented partial boards, not completed labelled tournaments. A witness is
```
012,345,016,234,056,123,047,135,246,035,146,025,367
```
with ascending and descending forced bits 190131353 and 11060070 (unordered pairs lexicographic, low bits first). Fill unused bits arbitrarily.

```js
const count=(n)=>{
const E=Array.from({length:n},()=>new Int32Array(n));let bit=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E[i][j]=E[j][i]=1<<bit++;
const a=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)a.push({t:[i,j,k],m:(1<<i)|(1<<j)|(1<<k),p:E[i][j]|E[j][k],q:E[i][k]});
const start=[0,a.findIndex(t=>String(t.t)==="3,4,5")],N=a.map(x=>a.map((y,j)=>[x.m&y.m,j]).filter(x=>!x[0]).map(x=>x[1]));
let nodes=0, best=0, witness=null, C={};
function dfs(path,p,q){
 ++nodes;const u=path.at(-1);
 for(const v of N[u]){
 if(path.includes(v))continue;
 const av=a[v];if(path.slice(1,-1).some(x=>!(a[x].m&av.m)))continue;
 const end=!(a[0].m&av.m);
 if(end&&((path.length+1)%2===0||path.length+1<5))continue;
 for(const [x,y] of [[av.p,av.q],[av.q,av.p]])if(!(p&y||q&x)){
  path.push(v);
  if(end){const l=path.length;C[l]=(C[l]??0)+1;if(l>best){best=l;witness={path:path.map(x=>a[x].t),p:p|x,q:q|y}}}
  else dfs(path,p|x,q|y);
  path.pop();
 }
 }
}
dfs(start,a[start[0]].p|a[start[1]].p,a[start[0]].q|a[start[1]].q);
return {n,nodes,best,witness,C}
};
console.log(count(8));
```
