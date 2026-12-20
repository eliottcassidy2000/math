# Row 88 is the last depth where pairs miss a genuine 47-wheel obstruction

For the first 262,144 normalized half-gaps, under the full odd-prime wheel through 47 and the usual band-and-parity observations, the last row at which a different integer output can hide from **every two-edit test** is exactly **88**. At every depth 89 or later, every tape changing the exact row contains a pair of edited gaps whose two-edits-only tape passes the same wheel and already changes that row. This extends the [four-pair result at row 110](https://github.com/eliottcassidy2000/math/blob/47b46cb76da276cdd251b0cf62e11d426f387f78/research/nemenyi-gilbreath-row110-exact-four-pair-omission-matching.md) in the earlier-depth direction. An isolated three-edit obstruction under independent bands is a different model; under the linked 47-wheel the terminal prime is fixed and the total number of edits is even.

## A 47-wheel-admitted, equal-span four-edit witness

At indices **225277, 225278, 225279, 225280**, use changes **(+2,−2,−2,+2)** in half-gap units. The unchanged endpoints are 3,126,661 and 3,126,727. The only altered prime positions become 3,126,671 = 1283×2437 and 3,126,709 = 739×4231. All listed factors exceed 47. The full edit turns the single row-88 entry at index **225231 from 0 to 2** and coalesces at row 89. Every admissible pair on its support has already coalesced by row 85, so the row-88 four-site clause has no smaller admissible bad subset.

## Why 88 is the last such row

Use the [full excursion composition replay](https://github.com/eliottcassidy2000/math/blob/dedc6b432106886b5cd396e678736d968ec0ecdb/research/erdos-gilbreath-row110-zero-queries-all-wheel-excursions.md) with the reference fixed to the actual tape and the target raised to [the sharp common binary row 128 for this wheel](https://github.com/eliottcassidy2000/math/blob/79149f3cb31bdf4cd6076f27e039676b154605a2/research/lagrange-gilbreath-wheel-47-sharp-binary-128-without-seed.md). Enumerate every complete primitive shift excursion, then group them by the one-sided right frontier so that groups have no interacting comparisons at any time before coalescence. The terminal displacement is zero on every path. In particular a valid two-edit tape is an individual primitive excursion, and its death time is read from that primitive replay. Every legal combination within each group receives its own independent replay.

For a local selection T with coalescence time c(T), compute m(T), the largest coalescence time of any admitted two-edit tape whose support lies in T, or zero if there is none. A row with c(T)>m(T) is pair-blind precisely in the interval m(T),…,c(T)−1 for that selection. The 6,379 groups and 110,284 nonempty local choices have maximum such endpoint **88**. Independent groups cannot manufacture a new discrepancy or cancel a discrepancy in another group because their changing support cells never meet. Therefore no complete tape has a pair-blind discrepancy at row 89 or later. After row 128 all tapes already agree. This is an actual finite-prefix selector certificate, not a universal statement for other wheels, prefixes, or deadlines.

```js

const N=262144,D=110,F=new Uint8Array(4000001),p=[];
for(let v=2;v<F.length&&p.length<N+2;v++)if(!F[v]){p.push(v);for(let z=v*v;z<F.length;z+=v)F[z]=1;}
const low=Uint8Array.from({length:N},(_,i)=>{const x=(p[i+2]-p[i+1])/2;return x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);});
function wheelPath(bands,Q){
 let cur=[3],layers=[],maxWidth=1;
 for(const l of bands){
  const next=new Map();
  for(const a of cur)for(const b of l<3?[l]:[l,l+2]){
   const z=a+2*b;
   if(Q.every(q=>z===q||z%q)&&!next.has(z))next.set(z,a);
  }
  if(!next.size)throw Error("no path");
  layers.push(Int32Array.from([...next].flat()));cur=[...next.keys()];maxWidth=Math.max(maxWidth,cur.length);
 }
 let z=cur[0];const r=new Int32Array(bands.length+2);r[0]=2;r[r.length-1]=z;
 for(let i=bands.length-1;i>=0;i--){
  const q=layers[i];let k=0;while(q[k]!==z)k+=2;
  z=q[k+1];r[i+1]=z;
 }
 return {r,maxWidth};
}

function certify(low,Q,p){
 const N=low.length,D=128,nom={maxWidth:null};
const R=[Uint8Array.from({length:N},(_,i)=>(p[i+2]-p[i+1])/2)];
for(let t=1;t<=D;t++){let a=R[t-1];R.push(Uint8Array.from({length:a.length-1},(_,i)=>Math.abs(a[i]-a[i+1])));}

const delta=x=>x<3?0:((Math.floor((x-3)/2)&1)?-2:2),d=Int8Array.from(R[0],delta);

let active=[],maxActive=0,maxShift=0,maxSpan=0,closed=0;
const counts={},pieces=[];
function allowed(i,H){const v=p[i+2]+4*H;return Q.every(q=>v===q||v%q);}
for(let i=0;i<N;i++){
 const next=[],s=d[i]/2;
 for(const {H,edits} of active){
  if(allowed(i,H))next.push({H,edits});
  if(s){
   const k=H+s;
   if(k&&allowed(i,k))next.push({H:k,edits});
   if(k&&allowed(i,k))next.at(-1).edits=[...edits,i];
   if(!k){
    const n=edits.length+1;counts[n]=(counts[n]??0)+1;maxSpan=Math.max(maxSpan,i-edits[0]);closed++;
    pieces.push([...edits,i]);
   }
  }
 }
 if(s&&allowed(i,s))next.push({H:s,edits:[i]});
 active=next;maxActive=Math.max(maxActive,active.length);for(const r of active)maxShift=Math.max(maxShift,Math.abs(r.H));
 if(active.length>200000)throw Error("too many");
}


pieces.sort((a,b)=>a[0]-b[0]||a.at(-1)-b.at(-1));
let ways=1n,groups=0,total=0,maxOpts=0,maxGroup=0,maxLife=0,which=null,stats={},fail=null,failType=null;
function replay(edits){
 let a=edits[0],b=edits.at(-1),right=b+2;
 const v=new Int16Array(D+b-a+2),w=v.slice();
 v.set(R[0].subarray(a,b+1));for(const j of edits)v[j-a]+=d[j];
 for(let t=1;t<=D;t++){
  const L=Math.max(0,a-1),U=Math.min(b,N-t-1),A=R[t-1],B=R[t];let l=U+1,r=L-1;
  for(let z=L;z<=U;z++){
   const x=z>=a?v[z-a]:A[z],y=z+1<=b?v[z+1-a]:A[z+1],q=Math.abs(x-y);
   w[z-L]=q;if(q!==B[z]){if(l>U)l=z;r=z;if(z===0&&q>1){failType=["wall",t,q];return null;}}
  }
  if(r<l){maxLife=Math.max(maxLife,t);return {right,t};}
  right=Math.max(right,r+t+2);v.set(w.subarray(l-L,r-L+1));a=l;b=r;
 }
 failType=["seed",a,b,[...v.subarray(0,b-a+1)]];
 return null;
}
const P=new Map;for(const q of pieces)if(q.length===2){const x=replay(q);if(!x)throw Error("single");P.set(q.join(),x.t);}
let maxPairBlind=-1,minSize=Infinity,witness=null,histo={},strong=null;
for(let k=0;k<pieces.length;){
 let opts=[[]],j=k,bar=pieces[k][0]+1;
 while(j<pieces.length&&pieces[j][0]<bar){
  const q=pieces[j++],old=opts.length;
  for(let r=0;r<old;r++){
   const u=opts[r];if(u.length&&u.at(-1)>=q[0])continue;
   const v=u.concat(q),z=replay(v);if(z===null){fail=v;break;}const end=z.right;
   if(v.length>=4){let max=0;for(let x=0;x<v.length;x++)for(let y=x+1;y<v.length;y++)max=Math.max(max,P.get(v[x]+","+v[y])??0);
    if(z.t>max&&z.t-1>=maxPairBlind){if(z.t-1>maxPairBlind||v.length<minSize){maxPairBlind=z.t-1;minSize=v.length;witness={v,max,death:z.t};}}
    if(z.t>max)histo[z.t-1]=(histo[z.t-1]??0)+1;
   }
   opts.push(v);bar=Math.max(bar,end);
  }
  if(fail)break;
  if(opts.length>50000){failType=["oversize",k,j,bar];break;}
 }
 if(fail||failType)break;
 const width=j-k;stats[width]=(stats[width]??0)+1;
 if(opts.length>maxOpts)which=[k,j,bar,pieces[k]];
 maxOpts=Math.max(maxOpts,opts.length);maxGroup=Math.max(maxGroup,width);
 total+=opts.length-1;ways*=BigInt(opts.length);groups++;k=j;
}

 if(fail||failType||active.length||groups!==6379||total!==110284||maxPairBlind!==88||minSize!==4||witness.v.join()!=='225277,225278,225279,225280'||witness.max!==85||witness.death!==89)throw Error(JSON.stringify({fail,failType,maxPairBlind,witness}));
console.log({groups,total,maxPairBlind,witness});
return;
 if(R.some(a=>a[0]>1)||R[D].some((v,i)=>v>((i&1)?1:2)))throw Error("wall or seed");
 let C=R[D];for(let j=0;j<2;j++)C=C.slice(1).map((v,i)=>Math.abs(v-C[i]));
 if(C.some(x=>x>1))throw Error("reset");
 return {N,closed,groups,total,maxOpts,maxGroup,maxLife,maxWidth:nom.maxWidth,last:p.at(-1),bits:ways.toString(2).length,seed:R[D],path:p};
}

certify(low,[3,5,7,11,13,17,19,23,29,31,37,41,43,47],p);

```
