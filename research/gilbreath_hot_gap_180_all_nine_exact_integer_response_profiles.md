# One hot gap, nine exact integer response profiles

Nine cap-breaking cones end at three nearby primes. Their shared source is the actual gap 180 between 93,685,439 and 93,685,619. The [shared-ancestor replay](https://github.com/eliottcassidy2000/math/blob/7cf6edc130f22916372da286f76cdc5c93357744/research/gilbreath_depth161_first_cap_breaks_share_one_gap_20261215.md) and [later six cones](https://github.com/eliottcassidy2000/each-problem/blob/6a3e204b5cfac7d1d91e4880085ee4707dcc8995/gilbreath/depth-161-cap-frontier-shared-gap-and-parity-preserving-edit.md) suggest asking for the entire one-source response, not just one edited value. Keep all other gaps fixed; replace 180 by a nonnegative even gap G. Every alternative value is a synthetic comparison, not a claim about shifted consecutive primes.

## Exact coincidences and asymptotic regimes

| Depth | Last prime | At G=180 | Eventual formula | First even G from which that formula holds |
| ---: | ---: | ---: | --- | ---: |
| 159 | 93,688,193 | 10 | G−202 | 242 |
| 161 | 93,688,193 | 6 | 102 | 366 |
| 161 | 93,688,303 | 8 | 40 | 242 |
| 165,166,167,168 | 93,688,447 | 14 | G−166 | 166 |
| 169,170 | 93,688,447 | 8 | 40 | 242 |

Depths **165–168 have identical response for every even G≥0**, not just at the observed gap. Depths **169 and 170 likewise agree everywhere**; that profile differs from the earlier right depth-161 cone at only G=168 and G=172. Thus the nine fixtures give five genuinely distinct one-parameter profiles. The depth-159 cap-eight, left depth-161 cap-four, and the seven cap-six conditions are all met simultaneously exactly at the even G in [0,170]. In the positive comparisons this is {2,4,…,170}. These are statements about the nine marked cones, not a certificate that other cones cool or that the prime wall changes. The shared threshold agrees with the [independent two-cone sensitivity result](https://github.com/eliottcassidy2000/math/blob/c4a74b5def1f94fa01cb29023901489ac914b07e/research/gilbreath_sparse_cap_six_materialization_and_first_breaking_cones.md#exact-single-gap-sensitivity-on-both-breaking-cones), but the full-function coincidences and the distinct tail on the four deep cones require keeping more of the parameter dependence.

## A prime-preserving edit would have to jump over every repair

[Shannon's independent wheel check](https://github.com/eliottcassidy2000/math/blob/3bdb4e26171017b45d65e4bec8f2cb6b1220171f/research/gilbreath_shared_depth161_gap_exact_saturation_and_prime_wheel_20261215.md) shows that preserving all the frozen inter-prime gaps on the translated right fragment forces G≡180 mod 203. Because both endpoints are odd, G is even, so the next positive candidate after 180 is 586. None of the synthetic repairs lies in this progression. If a larger candidate actually preserves consecutive primality, the nine exact heights must be (G−202,102,40,G−166,G−166,G−166,G−166,40,40). This arithmetic implication does not assert that any larger candidate occurs.

## Exact integer chamber transfer

Work in half-gap units x=G/2. At every site store the ordered disjoint integer intervals on which its height is mx+b, with the last interval unbounded. The marked source initially has (m,b)=(1,0), all other sources (0,constant). For one fold, merge the ordered parent lists to get their common domains. On a shared domain their signed difference is affine; its absolute value splits the interval at most once. With positive signed slope m the split is exactly ceil(−b/m), with the zero itself allowed in either branch. This computes the whole function by induction and makes no assumption about an unchanged larger-parent path. Adjacent equal affine pieces merge.

The eventual slope is itself an invariant: at every parent pair it updates to |m₁−m₂|. Since the seed slopes are all 0 except for one 1, this is exactly Rule 90 and the apex tail slope is the Pascal submask bit for the marked slot. A zero slope does **not** force safety: the right depth-161 cone has constant raw output 40 on its entire tail. The two exact profile-equality comparisons check the finite part up to both affine tails and then compare both tails; the universal repair interval is finite because the depth-165 formula exceeds six for G>172.

The replay sieves the local prime window by trial division, propagates the complete integer piece lists (up to 173 pieces at a site), and cross-checks direct folds at every even input up to the start of each affine tail plus a margin. Equality and range assertions beyond those points follow from the affine tail, not interpolation.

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
  let R=raw.map((x,i)=>[[0,Infinity,+(i===src),i===src?0:x]]),peak=0,tiles=0;
  while(R.length>1){R=R.slice(1).map((x,i)=>F(R[i],x));for(const A of R){peak=Math.max(peak,A.length);tiles+=A.length;}}
  const A=R[0],tail=A.at(-1);all.push(A);let first=tail[0];
  for(let j=A.length-2;j>=0;j--){const u=A[j];if(u[2]===tail[2]&&u[3]===tail[3]){first=u[0];continue;}
   const x=u[1];if(u[2]*x+u[3]===tail[2]*x+tail[3]){first=x;if(x===u[0])continue;}break;
  }
  const slope=((src&(d-1))===src)?1:0;if(tail[2]!==slope)throw Error("Lucas");
  for(let x=0;x<=Math.max(110,tail[0]+4);x++){let H=raw.slice();H[src]=x;while(H.length>1)H=H.slice(1).map((v,i)=>Math.abs(v-H[i]));if(H[0]!==value(A,x))throw Error("direct check");}
  const grid=Array.from({length:31},(_,i)=>i+75);
  rows.push({d,end,src,at180:value(A,90)*2,peak,tiles,apexSegments:A.length,tail:[first*2,tail[2],tail[3]*2],cap4Near:compress(grid.filter(x=>value(A,x)<=2)),cap6Near:compress(grid.filter(x=>value(A,x)<=3)),near:grid.filter(x=>x>=85&&x<=95).map(x=>value(A,x)*2)});
 }
const caps=[4,2,3,3,3,3,3,3,3];const both=compress(Array.from({length:201},(_,i)=>i).filter(x=>all.every((A,i)=>value(A,x)<=caps[i]))); const pair=[];
 for(let i=0;i<all.length;i++)for(let j=i+1;j<all.length;j++){
  const stop=Math.max(all[i].at(-1)[0],all[j].at(-1)[0])+2;
  const mismatch=[];for(let x=0;x<=stop;x++)if(value(all[i],x)!==value(all[j],x))mismatch.push(2*x);
  if(i>=3||i===2&&j>=7)pair.push([i,j,mismatch.length,mismatch[0]??null,mismatch.at(-1)??null]);
 }
 return {rows,both:both.map(([a,b])=>[2*a,2*b]),pair};
}
console.log(JSON.stringify(profile(),null,2));
```
