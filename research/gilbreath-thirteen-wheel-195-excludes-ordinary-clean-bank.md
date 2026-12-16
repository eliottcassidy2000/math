# A 195-row crown needs a nonordinary row

A 195-row thirteen-wheel crown cannot consist only of six- and seven-sets. This narrows the [166–195 mixed-weight compiler bracket](https://github.com/eliottcassidy2000/math/blob/f3c847ab11b546c293a179300cf17b8e40e949ea/research/gilbreath-thirteen-wheel-capacity-195-named-deficit-ledger.md), but it does not lower the unrestricted ceiling or say anything about an actual prime row. With the [four-central-weight reduction](https://github.com/eliottcassidy2000/math/blob/25cd615e03b95b77adbf14c8c25fb080653ac6cb/research/gilbreath-crown-puncture-four-forces-four-central-weights.md), such a crown must contain a five-set or an eight-set.

## Two names give packing budgets on the originals, not just on shadows

Take the low shore to be the six-sets and high shore the seven-sets, of sizes x and y respectively. For two names let the usual incidences be (i,j), (k,l) and overlaps (a,b). A fixed two-name bit pattern may be deleted without changing either directed difference, so each of the four patterns across both shores has at most 71 rows, by the [two-sided shadow bound](https://github.com/eliottcassidy2000/math/blob/1b88f6b3a6b1cb5ce372ea3b63922b4d502558bb/research/gilbreath-crown-two-sided-shadow-capacity-steiner-equality.md) on eleven coordinates. This gives
```
a+b, i+j-a-b, k+l-a-b, x+y-i-j-k-l+a+b <= 71.
```
The low 11 pattern is a packing of four-sets on eleven coordinates with no repeated triple. The high 00 pattern becomes the same kind of packing after complementing. Each has at most 35 rows: a fixed pair can have at most four disjoint remaining pairs; summing over the ten pairs through a point gives at most floor(40/3)=13 blocks through that point; summing degrees gives at most floor(11·13/4)=35. Thus a≤35 and y−j−l+b≤35. These are constraints on the original-slice inventory. In particular they are not another way to charge the same shadow sites.

On the shadow side, with no weight-eight rows the 11 high shadow lower bound is exactly 5b in the maximal-chain calculation, rather than the mixed bound ceil(30b/7). Use the existing two-coordinate slice inequalities and their complements with this sharper baseline.

## Replay

The ordinary total degrees are exactly U=6x and V=7y. Enumerate sorted multisets of thirteen coordinate marks with these sums, requiring an overlap pair that satisfies all tests for every pair of coordinates. There are only twelve such multisets: one at (68,127), six at (77,118), and five at (78,117). The star degrees are exact: the twelve low overlaps at (i,j) must sum to 5i, and the twelve high overlaps must sum to 6j. The sum of independently computed overlap ranges misses at least one such target in each multiset. The code keeps the previously proved general shore limits and cross-deficit screens; it does not assume a balanced split.

```js



function C(n,k){if(k<0||n<k)return 0;let r=1;for(let j=1;j<=k;j++)r=r*(n-j+1)/j;return r;}function K(m,j,q){let s=0;for(;m&&j;j--){while(C(q,j)>m)q--;m-=C(q,j);s+=C(q,j-1);q--;}return s;}
const K8=Array.from({length:1288},(_,i)=>K(i,8,13)),A=Array.from({length:793},(_,i)=>K(i,7,12)),B=Array.from({length:496},(_,i)=>K(i,8,12));
function bounds(x,y,i){const a=6*x-5*i;if(a>792||5*i>495)return null;return [Math.max(0,Math.ceil((A[a]+7*y-924)/6)),Math.min(y,Math.floor((792-Math.max(a,B[5*i]))/6))];}
function test(x,y,s1,s2,P){
 const zx=Math.floor((1144-6*x)/2),zy=Math.floor((1144-6*y)/2); P=P.filter(([i,j])=>i<=84+zx&&x-i<=132+zx&&y-j<=84+zy&&j<=132+zy);if(!P.length)return null;const I=P.map(a=>a[0]),J=P.map(a=>a[1]),mi=Math.min(...I),Mi=Math.max(...I),mj=Math.min(...J),Mj=Math.max(...J);
 const highX=6*x-Math.max(0,x-182),lowY=7*y+Math.max(0,y-182),L=6*x-Math.min(s2,4*Math.floor((1144-6*x)/2)),H=7*y+Math.min(s1,4*Math.floor((1144-6*y)/2));
 if(13*mi>highX||13*Mi<L||13*mj>H||13*Mj<lowY)return null;
 return [x,y,P,L,highX,lowY,H];
}
function frontier(t){
 const W=[];
 for(let x=0;x<=188;x++){const y=t-x;if(y<x||y>188)continue;
  const s1=1716-K8[6*x]-7*y,s2=1716-K8[6*y]-7*x;if(s1<0||s2<0)continue;
  const P=[];for(let i=0;i<=x;i++){const r=bounds(x,y,i);if(!r)continue;for(let j=r[0];j<=r[1];j++){const z=bounds(y,x,y-j);if(z&&x-i>=z[0]&&x-i<=z[1])P.push([i,j]);}}
  const R=test(x,y,s1,s2,P);if(R)W.push(R);
 }
 return W;
}



const H=(r,m)=>Array.from({length:C(11,r)+1},(_,n)=>K(n,11-r,11));
const V5=H(5),V4=H(4),V3=H(3);
function ck(x,y,i,j,k,l,a,b){
 const A0=6*x-5*(i+k)+4*a, B0=7*y-6*(j+l)+5*b;
 if(A0>=V5.length||V5[A0]+B0>462)return false;
 const A1=5*i-4*a,A2=5*k-4*a,B1=6*j-5*b,B2=6*l-5*b;
 return A1<V4.length&&A2<V4.length&&Math.max(A0,V4[A1])+B1<=462&&Math.max(A0,V4[A2])+B2<=462&&Math.max(A1,A2,V3[4*(a-(i===1&&k===1&&j===0&&l===0&&a===1?1:0))])+5*b<=330;
}
function choices(x,y,[i,j],[k,l]){
 const Z=[];
 for(let a=Math.max(0,i+k-x);a<=Math.min(i,k);a++)for(let b=Math.max(0,j+l-y);b<=Math.min(j,l);b++)
 if(a<=35&&y-j-l+b<=35&&a+b<=71&&x+y-i-j-k-l+a+b<=71&&i+j-a-b<=71&&k+l-a-b<=71&&ck(x,y,i,j,k,l,a,b)&&ck(y,x,y-j,x-i,y-l,x-k,y-j-l+b,x-i-k+a))Z.push([a,b]);
 return Z;
}

function sweep(x,y,P,L0,U0,V0,W0){
 const B=P.map(u=>P.map(v=>choices(x,y,u,v)));const BB=B.map(x=>x.map(Z=>{let a=1e9,b=-1,c=1e9,d=-1;for(const [s,t] of Z){a=Math.min(a,s);b=Math.max(b,s);c=Math.min(c,t);d=Math.max(d,t);}return [a,b,c,d]}));
 const G=Array.from({length:U0-L0+2},()=>new Int32Array(W0-V0+2));
for(let U=L0;U<=U0;U++)for(let V=V0;V<=W0;V++){
 let D=6*x-U,E=V-7*y,i=U-L0+1,j=V-V0+1;
 G[i][j]=G[i-1][j]+G[i][j-1]-G[i-1][j-1]+Number(K8[6*x+3*D]+7*y+E<=1716&&K8[6*y+3*E]+7*x+D<=1716);
}
function area(a,b,c,d){a=Math.max(L0,a)-L0;b=Math.min(U0,b)-L0+1;c=Math.max(V0,c)-V0;d=Math.min(W0,d)-V0+1;return a<b&&c<d&&G[b][d]-G[a][d]-G[b][c]+G[a][c]>0;}
let leaves=0,good=[];
  const S=[],dead=new Set;
  function dfs(L,n,u,v){
   if(n===0){
    if(!area(u,u,v,v))return false;const U=u,V=v;
    leaves++;
    for(let i=0;i<13;i++){
     let p=S[i],a=0,b=0,c=0,d=0;
     for(let j=0;j<13;j++)if(i!==j){
      const [s,t,z,k]=BB[p][S[j]];a+=s;b+=t;c+=z;d+=k;
     }
     if(a>5*P[p][0]||b<5*P[p][0]-(6*x-U)||c>6*P[p][1]+V-7*y||d<6*P[p][1])return true;
    }
    good.push([x,y,U,V,S.map(p=>P[p])]);return true;
   }
   if(!L.length||u+n*P[L[0]][0]>U0||u+n*P[L.at(-1)][0]<L0)return false;
   const H=L.map(p=>P[p][1]);
   if(!area(u+n*P[L[0]][0],u+n*P[L.at(-1)][0],v+n*Math.min(...H),v+n*Math.max(...H)))return false;
   const key=[n,u,v,...L].join(',');
   if(dead.has(key))return false;
   let any=false;
   L.forEach((p,k)=>{S.push(p);if(dfs(L.slice(k).filter(q=>B[p][q].length),
      n-1,u+P[p][0],v+P[p][1]))any=true;S.pop();});
   if(!any)dead.add(key);
   return any;
  }
  dfs(P.map((_,i)=>i),13,0,0);
 return [leaves,good];
}
const cache=new Map;


const out=[];
for(const [x,y,P,L,U,V,W] of frontier(195).filter(([x,y])=>x<=185&&y<=185&&10*(2860-15*y)>=348*x-5*x*x&&10*(2860-15*x)>=348*y-5*y*y)){
  if(U!==6*x||V!==7*y)continue;
  const [n,R]=sweep(x,y,P,U,U,V,V);
  if(R.length)throw Error("survivor "+x);
  if(n)out.push([x,y,n]);
}
if(JSON.stringify(out)!=="[[68,127,1],[77,118,6],[78,117,5]]")throw Error(JSON.stringify(out));
console.log(out);

```
