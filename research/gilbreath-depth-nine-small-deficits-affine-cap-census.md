# Depth nine: five integer-deficit slices, at every cap at once

[Euler's all-cap unit-deficit result](https://github.com/eliottcassidy2000/math/blob/592756230ea1e5a56fcec337d65f8b968a596983/research/euler-gilbreath-unit-deficit-depth-nine-all-caps.md) extends to deficits d=1,2,3,4,5. For every integer M≥d, the exact maximum of the smaller endpoint distance in depth nine with apex M−d is
```
min(4d, floor(M/2)).
```
The upper replay does not enumerate caps or posit a stabilization threshold. It carries the cap symbolically through both endpoint histories and compares their feasible intervals.

For M≥8d a common attaining family is
```
[M−4d, 2d, M−d, 0, M, 0, 0, 0, d, 4d].
```
Writing x=M/d≥8, its first row after division by d is (x−6,x−3,x−1,x,x,0,0,1,3), and row five is (0,x−1,x−1,x−1,x−1). The last four updates leave x−1, and both endpoint distances were 4. For the small caps the upper bound floor(M/2) is immediate and an integer side replay verifies attainment.

## Affine inverse paths

Retain the full marked larger-parent word and its telescoping losses ℓ_0,…,ℓ_9. There are binom(d+9,9) loss compositions. Fixing one of them fixes the mark and sibling at each step as M minus the remaining deficit and the next loss, respectively. The two exterior sides then reconstruct independently. This is the two-side gluing used in [Hadamard's unit-deficit extension](https://github.com/eliottcassidy2000/math/blob/5c1bba15d866a23eae493e542efb17f596efbd1a/research/hadamard-gilbreath-unit-deficit-sharp-depth-seventeen.md), but with a shared symbolic parameter instead of a chosen cap.

Each exterior value stores a pair (a,b) meaning aM+b. Inverting |x−y|=z branches to y+z or y−z. Intersect the current integer-cap interval with 0≤aM+b≤M at every branch. At the target endpoint also impose 4d+1≤aM+b≤M−4d−1. These are all linear interval intersections, even when the upper cap bound is initially infinite. A side-only success is not a cone: take the union of its intervals, then read the other side only on those intervals. A joint surviving cap would give a true counterexample by gluing the two affine histories at that cap. None survives for d≤5. Caps M≤8d+1 cannot violate the bound; caps above are searched simultaneously. When the marked site is an endpoint, it has deviation at most d, so it need not be searched for this violation.

## Standalone integer replay

The first routine gives no surviving caps; the second routine checks small-cap attainment. All finite arithmetic is exact in the range shown: coefficients at depth nine are small integers, and the floor or ceiling divisions have a gap from the nearest integer at least the reciprocal of the small integer denominator whenever the quotient is nonintegral.

```js
function allCaps(n,d){
 const W=Array(n).fill(0),loss=Array(n+1).fill(0),rem=loss.slice();
 const rows=[0,1].map(()=>Array.from({length:n+1},()=>Array(n)));
 let calls=0,plans=0,seen=0;
 function side(s,lo,hi,stop){
  const rr=rows[s];let found=[],target=4*d+1;
  go(0,0,lo,hi);
  if(stop)return found;
  found.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);let merged=[];
  for(let x of found){if(merged.length&&x[0]<=merged.at(-1)[1]+1)merged.at(-1)[1]=Math.max(merged.at(-1)[1],x[1]);else merged.push(x.slice());}
  return merged;
  function go(k,len,l,h){
   if(k===n){if(!len)return false;const [a,b]=rr[k][len-1];return take(a,b,l,h,target,(l,h)=>{found.push([l,h]);return stop});}
   const grow=+(W[k]!==s),old=rr[k],out=rr[k+1];
   const init=grow?[0,loss[k]]:[1,-rem[k+1]];if(grow)out[0]=init;
   return read(0,init,l,h);
   function read(j,val,l,h){
     if(j===len)return go(k+1,len+grow,l,h);
     const v=old[j];for(let sign of [1,-1]){if(sign===-1&&!v[0]&&!v[1])continue;
       const a=val[0]+sign*v[0],b=val[1]+sign*v[1];
       if(take(a,b,l,h,0,(l,h)=>{out[j+grow]=[a,b];return read(j+1,out[j+grow],l,h)}))return true;
     }return false;
   }
  }
  function take(a,b,l,h,t,cb){
    if(a>0)l=Math.max(l,Math.ceil((t-b)/a));else if(a<0)h=Math.min(h,Math.floor((t-b)/a));else if(b<t)return false;
    let c=1-a;if(c>0)l=Math.max(l,Math.ceil((t+b)/c));else if(c<0)h=Math.min(h,Math.floor((t+b)/c));else if(-b<t)return false;
    return l<=h?cb(l,h):false;
  }
 }
 for(let w=0;w<1<<(n-1);w++){
  let ones=0;for(let k=1;k<n;k++)ones+=(W[k]=(w>>(k-1))&1);
  if(!ones||ones===n)continue;
  const s=2*ones<=n?0:1;
  each(0,d);
  function each(k,r){
   rem[k]=r;if(k<n){for(let j=0;j<=r;j++){loss[k]=j;each(k+1,r-j)}return;}
   loss[k]=r;plans++;
   const V=side(s,8*d+2,Infinity,false);calls++;
   for(const [l,h]of V){
      calls++;const bad=side(1-s,l,h,true);
      if(bad.length){seen++;throw Error(JSON.stringify({bad,w:[...W],loss:[...loss]}));}
   }
  }
 }
 return [d,plans,calls,seen];
}

function boundByLoss(N,M,delta,depthCut=Infinity){
 const W=new Int8Array(N),loss=new Int32Array(N+1),rem=new Int32Array(N+1),sideTables=[0,1].map(()=>Array.from({length:N+1},()=>new Int32Array(N))), res={val:-1};let mark=M-delta;
 function max(s,cut){
  const rows=sideTables[s];let best=-1,save;
  function go(k,len){
   if(k===N){const h=len?rows[k][len-1]:M-loss[N],v=Math.min(h,M-h);if(v>best){best=v;save=rows[k].slice(0,len)}return best>=cut;}
   const grow=+(W[k]!==s), old=rows[k],dst=rows[k+1],L=loss[k];
   if(grow)dst[0]=L;
   return read(0,grow?L:M-rem[k+1]);
   function read(j,a){
    if(j===len)return go(k+1,len+grow);
    const b=old[j],x=a+b,y=a-b;
    if(x<=M){dst[j+grow]=x;if(read(j+1,x))return true;}
    if(b&&y>=0){dst[j+grow]=y;if(read(j+1,y))return true;}
    return false;
   }
  }
  go(0,0);return [best,save];
 }
 for(let w=0;w<(1<<(N-1));w++){
  let r=0;for(let k=1;k<N;k++)r+=(W[k]=(w>>(k-1))&1);
  const s=(2*r<=N?0:1);each(0,delta);
  function each(k,left){
   rem[k]=left;
   if(k!==N){for(let j=0;j<=left;j++){loss[k]=j;each(k+1,left-j)}return;}
   loss[k]=left;
   const [a,u]=max(s,Infinity);if(a<=res.val)return;
   const [b,v]=max(1-s,a);const h=Math.min(a,b);if(h<=res.val)return;
   const base=[...(s===0?u:v)].reverse().concat(M-loss[N],[...(s===0?v:u)]);
   let row=base;while(row.length>1)row=row.slice(1).map((x,j)=>Math.abs(x-row[j]));
   if(row[0]!==mark||Math.min(base[0],M-base[0],base[N],M-base[N])!==h)throw Error("replay");
   Object.assign(res,{val:h,base,word:[...W].join(""),loss:[...loss]}); if(h===Math.floor(M/2)) throw res;
  }
 }
 return res;
}

for (let d=1;d<=5;d++) {
  console.log(allCaps(9,d)); // [d, plans, side calls, 0]
  for (let M=d;M<8*d;M++) {
    try {
      if (boundByLoss(9,M,d).val!==Math.floor(M/2)) throw Error("missing");
    } catch (w) {
      if (!w.base || w.val!==Math.floor(M/2)) throw w;
    }
  }
}
```

For d=1 through 5 the numbers of turn-and-loss plans checked for the upper test are 2,550; 14,025; 56,100; 182,325; and 510,510. Caps are not a loop variable in this upper test.

Archive transfers: [the rooted gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) keeps the shared comparison on one parameter; the [marked measured-loss ledger](https://github.com/eliottcassidy2000/math/blob/47e46a9837ed52d6d01879ce0db9bd03b39a9097/research/gilbreath-real-cap-weighted-online-site-test.md) retains rather than averages the exact loss placements; the [partial cap-bit lemma](https://github.com/eliottcassidy2000/math/blob/f34e67517c5d7a72dba00a70fa50c66c0adf290d/research/gilbreath-depth-nine-partial-cap-bits-bound-ten.md) provides a real-cone upper bound, distinct from this exact integer slice. No statement for consecutive primes or arbitrary real loss vectors is implied.
