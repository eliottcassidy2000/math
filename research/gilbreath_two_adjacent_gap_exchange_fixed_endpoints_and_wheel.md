# Adjacent-gap exchange: what a synthetic repair cannot realize on consecutive primes

The first cap-breakers share the actual gap 180 and the immediately preceding gap 46. The [frozen one-gap profile](https://github.com/eliottcassidy2000/math/blob/6f8146a5bcf7e9765d3d02de05690750e8c12e1f/research/gilbreath_hot_gap_180_all_nine_exact_integer_response_profiles.md) lets only gap 180 change. Here allow both to change, keeping the outer endpoints fixed: replace (46,180) by (226−G,G), with positive even entries. This changes precisely one intermediate label, retaining every other label's value. It is synthetic unless that changed label can actually be a consecutive prime. The earlier gap is outside the depth-165 cone ending at 93,688,447; the replay does not insert it into that cone.

## Exact synthetic outcomes

The tests are the same nine marked cap tests: depth 159 cap eight, the left depth-161 cap four, the right depth-161 cap six, and depths 165–170 cap six. All nine pass precisely at G in {14} ∪ {18,20,…,164} ∪ {168,172}. Among moves preserving every prime-label residue mod 4, G≡0 mod 4, so the successful range reduces to {20,24,…,172}. In this model the closest parity-preserving joint repair is **(54,172)** rather than changing the hot gap alone: at (54,172) the nine heights are (2,2,4,6,6,2,2,0,0). Moving only the hot gap while preserving parity reaches at most 168 in the joint repair range.

Fixing just the first two breach outcomes is weaker than repairing every test. For example at G=176 the two depth-161 heights are (2,4), but depths 165 and 166 are both 10. Conversely the pair of depth-161 heights (6,8) still identifies G=180 within this fixed-total exchange. The finite replay enumerates all 112 possible positive even G values, both by literal folds and by the affine-chamber transfer. The allowed set is not monotone on all even G.

## Why the small repair cannot be prime-preserving

In the actual sequence the three labels at the edited gaps are 93,685,393; 93,685,439; 93,685,619. By consecutiveness the only prime strictly between the two fixed endpoints is the existing middle label. Thus there is no nontrivial prime replacement at all on this exchange line.

More generally, keep the left fragment fixed and allow the right fragment to translate, preserving its internal gaps. Its translation is the change Δ in the sum of the two marked gaps. As in [the frozen-fragment wheel audit](https://github.com/eliottcassidy2000/math/blob/3bdb4e26171017b45d65e4bec8f2cb6b1220171f/research/gilbreath_shared_depth161_gap_exact_saturation_and_prime_wheel_20261215.md), the right fragment occupies every nonzero class at each of the twelve primes 2,3,5,7,11,13,17,19,23,29,37,43. Any prime-preserving variation therefore has Δ divisible by **10,293,281,928,930**. The value Δ=0 gives only the unchanged middle label. Since the combined gap is positive, any other candidate would have to increase the sum by at least that modulus. This is a necessary condition, not an actual large-gap construction.

```js
function profile(){
 const p=[];for(let v=93685321;v<=93688447;v+=2){let ok=true;for(let d=3;d*d<=v;d+=2)if(v%d===0){ok=false;break;}if(ok)p.push(v);}
 const W=[[159,93688193],[161,93688193],[161,93688303],...[165,166,167,168,169,170].map(d=>[d,93688447])];
 function add(R,l,h,m,b){if(l>h)return;const a=R.at(-1);if(a&&a[1]+1===l&&a[2]===m&&a[3]===b)a[1]=h;else R.push([l,h,m,b]);}
 function F(A,B){const R=[];let i=0,j=0;while(i<A.length&&j<B.length){
  const x=A[i],y=B[j],l=Math.max(x[0],y[0]),h=Math.min(x[1],y[1]);let m=x[2]-y[2],b=x[3]-y[3];
  if(l<=h){if(m<0){m=-m;b=-b;}if(!m)add(R,l,h,0,Math.abs(b));else{
   const k=Math.ceil(-b/m);add(R,l,Math.min(h,k-1),-m,-b);add(R,Math.max(l,k),h,m,b);
  }}
  if(x[1]<=y[1])i++;if(y[1]<=x[1])j++;
 }return R;}
 function value(A,x){const a=A.find(y=>y[0]<=x&&x<=y[1]);return a[2]*x+a[3];}
 function compress(points){const R=[];for(const x of points){const a=R.at(-1);if(a&&a[1]+1===x)a[1]=x;else R.push([x,x]);}return R;}
 const rows=[], all=[];
 for(const [d,end] of W){
  const e=p.indexOf(end),s=e-d,raw=p.slice(s+1,e+1).map((x,i)=>(x-p[s+i])/2),src=p.indexOf(93685439)-s;if(raw[src]!==90)throw Error("source");
  if(src>0&&raw[src-1]!==23)throw Error("previous gap");
  let R=raw.map((x,i)=>[[1,112,i===src?1:i===src-1?-1:0,i===src?0:i===src-1?113:x]]),peak=0,tiles=0;
  while(R.length>1){R=R.slice(1).map((x,i)=>F(R[i],x));for(const A of R){peak=Math.max(peak,A.length);tiles+=A.length;}}
  const A=R[0],tail=A.at(-1);all.push(A);let first=tail[0];
  for(let j=A.length-2;j>=0;j--){const u=A[j];if(u[2]===tail[2]&&u[3]===tail[3]){first=u[0];continue;}
   const x=u[1];if(u[2]*x+u[3]===tail[2]*x+tail[3]){first=x;if(x===u[0])continue;}break;
  }
  const slope=((src&(d-1))===src)?1:0;
  for(let x=1;x<=112;x++){let H=raw.slice();H[src]=x;if(src>0)H[src-1]=113-x;while(H.length>1)H=H.slice(1).map((v,i)=>Math.abs(v-H[i]));if(H[0]!==value(A,x))throw Error("direct check");}
  const grid=Array.from({length:31},(_,i)=>i+75);
  rows.push({d,end,src,at180:value(A,90)*2,peak,tiles,apexSegments:A.length,tail:[first*2,tail[2],tail[3]*2],cap4Near:compress(grid.filter(x=>value(A,x)<=2)),cap6Near:compress(grid.filter(x=>value(A,x)<=3)),near:grid.filter(x=>x>=85&&x<=95).map(x=>value(A,x)*2)});
 }
const caps=[4,2,3,3,3,3,3,3,3]; const pair=[];
 for(let i=0;i<all.length;i++)for(let j=i+1;j<all.length;j++){
  const stop=112;
  const mismatch=[];for(let x=1;x<=stop;x++)if(value(all[i],x)!==value(all[j],x))mismatch.push(2*x);
  if(i>=3||i===2&&j>=7)pair.push([i,j,mismatch.length,mismatch[0]??null,mismatch.at(-1)??null]);
 }
 const sets=Array.from({length:112},(_,i)=>i+1);
 const heights=x=>all.map(A=>2*value(A,x));
 const mode=(cond)=>sets.filter(cond).map(x=>2*x);
 return {rows, pair, allPass:mode(x=>heights(x).every((h,i)=>h<=2*caps[i])), parityPass:mode(x=>x%2===0&&heights(x).every((h,i)=>h<=2*caps[i])), sameTwo:mode(x=>heights(x)[1]===6&&heights(x)[2]===8), sameAll:mode(x=>heights(x).join()==="10,6,8,14,14,14,14,8,8"), sample:[170,172,174,176,178,180,182,184,186,188,190].map(G=>[G,heights(G/2)])};
}
console.log(JSON.stringify(profile(),null,2));
```
