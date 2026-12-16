# Thirteen wheels: capacity at most 197

This improves the upper bound of 198 for the two-witness disjoint-tile crown bank on thirteen coordinates. The known 166-row construction is unchanged. The result concerns the full mixed-weight model, not a fixed-seed exchange or prime-gap realizability.

**Definitions.** Let x,y count original supports of weights at most six and at least seven. Lift the immediate lower shadows of the low rows to rank five (A), and those of the high rows down to rank six (B). The shadows are antichains and no A lies in B. Apply the same construction after complementing all rows. Let (i,j),(k,l) count low and high rows at each of two named coordinates; let (a,b) count rows containing both.

**Two-coordinate shadow inequalities.** Lower bounds for the A slices 00,10,01 are A0=6x−5(i+k)+4a, A1=5i−4a, A2=5k−4a. Lower bounds for the B slices 00,10,01,11 are B0=7y−6(j+l)+5b, B1=6j−5b, B2=6l−5b, B3=ceil(30b/7). For verification, an original row of weight w meeting an s-element slice exactly contributes at least (w−s)·C(11,r−s)/C(11,w−1−s), with r=5 for A and r=6 for B, in the count summed over rows. A row with one extra named coordinate contributes at least C(11,r−s)/C(11,w−1−s); one with two extra gives no immediate shadow in that slice. This follows by random maximal-chain counting in the eleven other positions, because all immediate shadows in that slice form an antichain. Taking the minima over low weights 2–6 or high weights 7–11 gives the listed formulas. The nonintegral B3 bound matters: a weight-eight exact 11-row contributes 30/7, below the weight-seven contribution of 5.

Let V5,V4 be minimum sizes of the upper shadow of rank-five and rank-four families on eleven points, calculated by complementing and applying Kruskal–Katona. Reject if V5(A0)+B0>462; max(A0,V4(A1))+B1>462; max(A0,V4(A2))+B2>462; or max(A1,A2)+B3>330. Contributions from distinct A slices may overlap, so take a maximum, not a sum. Repeat with complement marks (y−j,x−i),(y−l,x−k), intersections (y−j−l+b,x−i−k+a), and shores (y,x).

**Joint degree ledger.** Enumerate the multisets of 13 one-coordinate profiles with allowed total degrees U,V. Each pair needs an admissible (a,b), even two copies of an identical one-coordinate profile. For a named coordinate with marks (i,j), the sum of its twelve a's must be in [5i−(6x−U),5i] and the sum of its b's in [6j,6j+(V−7y)]: each original row containing this coordinate makes exactly w−1 contributions. Summing independently computed min/max overlap values gives a safe filter; it does not assert independently chosen overlaps can all coexist.

**Exact outcome at 198.** Starting from 18 count profiles, the pair test leaves 84 coordinate multisets. The degree ledger leaves only (99,99), with every coordinate having marks (43,56) and all pairs having overlaps (17,30). The total high degree is 728, so at least one high row has weight greater than seven. Choose any two coordinates missing from that row; such a pair exists because no row can have weight greater than eleven in a family with two directed differences ≥2. For this pair A0=232, V5(A0)=291, B0=171, and 291+171=462. The chosen high row contributes strictly more than seven to B00: its factor is w·C(11,6)/C(11,w−1)>7. All the other contributions are at least the ones already counted. Therefore the saturated inequality fails. Taking subfamilies preserves the two directed differences, so excluding 198 gives the cap of 197. This does not exhibit a 197-row family.


## Standalone replay

The code extends the [one-coordinate shadow proof](https://github.com/eliottcassidy2000/math/blob/59b44f39f9f1977bda13f265346e314a47549aea/research/gilbreath-thirteen-wheel-two-witness-capacity-201-upper.md) and uses the [198 upper-bound tests](https://github.com/eliottcassidy2000/math/blob/ce95dd63782a9aac6ab9ff0d908c3416f0130830/research/gilbreath-thirteen-wheel-capacity-198-named-cross-deficit.md).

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
const V5=H(5),V4=H(4);
function ck(x,y,i,j,k,l,a,b){
 const A0=6*x-5*(i+k)+4*a, B0=7*y-6*(j+l)+5*b;
 if(A0>=V5.length||V5[A0]+B0>462)return false;
 const A1=5*i-4*a,A2=5*k-4*a,B1=6*j-5*b,B2=6*l-5*b;
 return A1<V4.length&&A2<V4.length&&Math.max(A0,V4[A1])+B1<=462&&Math.max(A0,V4[A2])+B2<=462&&Math.max(A1,A2)+Math.ceil(30*b/7)<=330;
}
function choices(x,y,[i,j],[k,l]){
 const Z=[];
 for(let a=Math.max(0,i+k-x);a<=Math.min(i,k);a++)for(let b=Math.max(0,j+l-y);b<=Math.min(j,l);b++)
 if(ck(x,y,i,j,k,l,a,b)&&ck(y,x,y-j,x-i,y-l,x-k,y-j-l+b,x-i-k+a))Z.push([a,b]);
 return Z;
}

function sweep(x,y,P,L0,U0,V0,W0){
 const B=P.map(u=>P.map(v=>choices(x,y,u,v)));
 let leaves=0,good=[];
  const S=[],dead=new Set;
  function dfs(L,n,u,v){
   if(n===0){
    if(u<L0||u>U0||v<V0||v>W0)return false;const U=u,V=v;
    leaves++;
    for(let i=0;i<13;i++){
     let p=S[i],a=0,b=0,c=0,d=0;
     for(let j=0;j<13;j++)if(i!==j){
      const Z=B[p][S[j]],A=Z.map(z=>z[0]),H=Z.map(z=>z[1]);
      a+=Math.min(...A);b+=Math.max(...A);c+=Math.min(...H);d+=Math.max(...H);
     }
     if(a>5*P[p][0]||b<5*P[p][0]-(6*x-U)||c>6*P[p][1]+V-7*y||d<6*P[p][1])return true;
    }
    good.push([x,y,U,V,S.map(p=>P[p])]);return true;
   }
   if(!L.length||u+n*P[L[0]][0]>U0||u+n*P[L.at(-1)][0]<L0)return false;
   const H=L.map(p=>P[p][1]);
   if(v+n*Math.min(...H)>W0||v+n*Math.max(...H)<V0)return false;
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
const F=frontier(198).filter(([x,y])=>x<=185&&y<=185
 &&10*(2860-15*y)>=348*x-5*x*x&&10*(2860-15*x)>=348*y-5*y*y);
let seen=0,S=[];for(const args of F){const [n,g]=sweep(...args);seen+=n;S.push(...g);}
if(F.length!==21||seen!==84||S.length!==1)throw Error('census');
const [x,y,U,V,P]=S[0];
if(x!==99||y!==99||U!==559||V!==728||P.some(([i,j])=>i!==43||j!==56)
 ||JSON.stringify(choices(x,y,P[0],P[1]))!=='[[17,30]]'||V5[232]!==291)
 throw Error('saturated slice');

```
