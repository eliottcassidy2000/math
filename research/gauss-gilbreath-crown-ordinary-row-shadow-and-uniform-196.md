# The ordinary rows also pay: corrected crown shadow tariff

**Corrected result.** The tariff by itself excludes 12 of the 15 coordinate-uniform candidates for 196 rows. The overall bracket remains 166–196. This is the finite compiler, not the actual prime wall.

Erdős and Hardy caught an off-by-one in the previous commit: deleting an extra named point does not delete an unnamed point. The corrected denominator and table follow. Hardy's additional deficit check is separate from the replay here.

## A sharper bill that remembers the ordinary rows

Use the named-coordinate shadows, notation and source tests of [Euler's 197 bound](https://github.com/eliottcassidy2000/math/blob/e4b3805525927ef04a32564db7436d5310f91188/research/gilbreath-thirteen-wheel-capacity-197-two-coordinate-shadow.md) and [Kaczynski's 196 bound](https://github.com/eliottcassidy2000/math/blob/23701cc2fe947ab11f8b168e3f2cea5a05d07edb/research/gilbreath-thirteen-wheel-capacity-196-joint-shadow-surplus.md). For each unordered pair of names, split the baseline slack into 00, the sum of 10 and 01, and 11. In these notes the source bill is in sevenths of a shadow; the table below uses thirty-fifths. Keep the same minimum lower bounds on the A-shadow and the same jointly admissible intersections. A high row of weight w contributes the following exact amount *above the source B-baseline*, summed over all unordered pairs:

| w | 00 | 10+01 | 11 |
|---:|---:|---:|---:|
| 7 | 0 | 0 | 525 |
| 8 | 2030 | 1400 | 0 |
| 9 | 6090 | 7560 | 900 |
| 10 | 15855 | 25830 | 5850 |
| 11 | 47495 | 88550 | 26400 |

Here "exact" means the computed shadow lower bound by chain weights, not the cardinality of the actual shadow. For t=0,1,2 named ones, there are P=C(w,t)C(13−w,2−t) exact pattern incidences and Q=(t+1)C(w,t+1)C(13−w,1−t) incidences with one extra named one (Q=0 for t=2). For t=1 this counts both orientations once each. Multiply P by
`35*((w-t)*C(11,6-t)/C(11,w-1-t)-b_t)`, with b=(7,6,30/7), and Q by `35*(C(11,6-t)/C(11,w-1-t)-1)`. This follows by deleting one element of the row, then summing probabilities that the resulting immediate shadow belongs to a uniformly random maximal chain on the unnamed coordinates. Across rows these immediate shadows are antichains, so their chain weights add. The reserve from every row (including weight seven) must fit into the pair budgets. A weight-seven row containing both names pays above 30/7 in 11, and pays exactly the baseline in each single-name slice when the other name is deleted.

All three columns are discretely convex. For y high rows and total excess E=V−7y, write E=ky+r, 0≤r<y. Each coordinate of the cumulative bill is bounded below by (y−r) times row 7+k plus r times row 8+k (discard the second term if r=0). Indeed smoothing a pair of weights differing by at least two weakly decreases **all three** costs at once. This is the exact minimum over unconstrained weight inventories, not a claim that the minimizing inventory is realized by a bank. Check each nonempty subset of the three columns: for each pair of names first maximize the combined slack over admissible (a,b), then sum over pairs. Repeat on the complementary shore with x rows and E'=6x−U. Independently maximizing different pairs only enlarges the possible supply.

## Result at 196

Under coordinate-uniform marks, all 78 pairs are equivalent in the relaxed tests. The source 196 proof's tests applied to total 196 leave exactly 15 coordinate-uniform candidate profiles. The corrected bill excludes 12 of them and leaves exactly (95,101,43,55), (96,100,43,55), and (98,98,44,54), in the order (x,y,low degree,high degree). For example, x=y=98 with markings (45,53) fails in the 11 column alone (39780 available versus 49875 necessary in thirty-fifths).

The replay below uses the two cited source programs unchanged except for collecting the 196 frontier, and tests only coordinate-uniform profiles. It is not an all-profile 196 certificate. One can combine the sharpened bill with a joint two-shore allocation by keeping the same intersections in both slack tests, rather than maximizing the two sides separately.

## Standalone exact replay (JavaScript)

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
 return A1<V4.length&&A2<V4.length&&Math.max(A0,V4[A1])+B1<=462&&Math.max(A0,V4[A2])+B2<=462&&Math.max(A1,A2,V3[4*(a-(i===1&&k===1&&j===0&&l===0&&a===1?1:0))]??Infinity)+Math.ceil(30*b/7)<=330;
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


const cache=new Map;function bill(x,y,R,m){let sum=0;for(let i=0;i<13;i++)for(let j=i+1;j<13;j++){
 const [u,s]=R[i],[v,t]=R[j],k=[x,y,u,s,v,t,m].join();
 let M=cache.get(k);
 if(M===undefined){M=Math.max(...choices(x,y,R[i],R[j]).map(([a,b])=>{
   let A0=6*x-5*(u+v)+4*a,A1=5*u-4*a,A2=5*v-4*a,A3=4*(a-(u===1&&v===1&&s===0&&t===0&&a===1?1:0));
   let r=[7*(462-V5[A0]-(7*y-6*(s+t)+5*b)),7*(462-Math.max(A0,V4[A1])-(6*s-5*b)),7*(462-Math.max(A0,V4[A2])-(6*t-5*b)),7*(330-Math.max(A1,A2,V3[A3]))-30*b];
   return r.reduce((z,a,s)=>z+(m>>s&1?a:0),0);
  }));cache.set(k,M);}
 sum+=M;
}
return sum;
}

const cost=[[0,0,525],[2030,1400,0],[6090,7560,900],[15855,25830,5850],[47495,88550,26400]], masks=[0,1,6,7,8,9,14,15];
function price(y,E,j){const k=Math.floor(E/y),r=E%y;const f=(a)=>cost[a].reduce((z,c,s)=>z+(((j>>s)&1)?c:0),0);return (y-r)*f(k)+(r?r*f(k+1):0);}
const old=[],keep=[];
for(const [x,y,P,l,u,v,w] of frontier(196).filter(([x,y])=>x<=185&&y<=185&&10*(2860-15*y)>=348*x-5*x*x&&10*(2860-15*x)>=348*y-5*y*y))for(const p of P){const [a,b]=p,U=13*a,V=13*b,D=6*x-U,E=V-7*y;if(U<l||U>u||V<v||V>w)continue;const Q=choices(x,y,p,p);if(!Q.length)continue;
const aa=Q.map(q=>12*q[0]),bb=Q.map(q=>12*q[1]);if(Math.min(...aa)>5*a||Math.max(...aa)<5*a-D||Math.min(...bb)>6*b+E||Math.max(...bb)<6*b)continue;
const R=Array.from({length:13},()=>p),Z=R.map(([a,b])=>[y-b,x-a]);if(![7,15].every(j=>bill(x,y,R,j)>=686*E&&bill(y,x,Z,j)>=686*D))continue;old.push([x,y,a,b]);if([1,2,3,4,5,6,7].every(j=>5*bill(x,y,R,masks[j])>=price(y,E,j)&&5*bill(y,x,Z,masks[j])>=price(x,D,j)))keep.push([x,y,a,b]);
}if(old.length!==15||JSON.stringify(keep)!=='[[95,101,43,55],[96,100,43,55],[98,98,44,54]]') throw Error('uniform crown census');
console.log(keep);
```
