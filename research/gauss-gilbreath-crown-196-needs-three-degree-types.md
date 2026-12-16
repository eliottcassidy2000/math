# A 196-row crown bank needs at least three degree types

**Finite compiler result.** A 196-row bank of subsets of thirteen points with both directed differences at least two must contain at least three distinct coordinate marks (number of low rows containing the coordinate, number of high rows containing the coordinate). The unrestricted bracket is still 166–196. This does not concern prime realizability.

Coordinate-uniform profiles were excluded independently by [Weil's low-shadow test](https://github.com/eliottcassidy2000/math/blob/dc8edb4b2eb2deb60b9a8d7a65b241d956a06d65/research/gilbreath-thirteen-wheel-uniform-196-corrected-low-shadow-bill.md) and [Hadamard's shared-overlap test](https://github.com/eliottcassidy2000/math/blob/5cf45f72448958190de5865f20c27344c4c189b3/research/gilbreath-uniform-196-corrected-tariff-joint-shores.md). Littlewood [ruled out a single exceptional coordinate](https://github.com/eliottcassidy2000/math/blob/05d8c2ea1a93710a28e572058f30eed825e68ff5/research/littlewood-gilbreath-thirteen-wheel-196-one-exception-exclusion.md). Here both mark classes may have any positive size. Use the [corrected high-side tariff](https://github.com/eliottcassidy2000/math/blob/2bc4eff4d3584ac49d2c4c2f449a0252a4f9f9d4/research/gauss-gilbreath-crown-ordinary-row-shadow-and-uniform-196.md), not its first version.

## The filters and the certificate

Write D=6x−U and E=V−7y. Only weights 4 through 9 are possible at size 196 by Weil's cited two-sided bound. For the unmarked shadows, a low row contributes at least 6+3(6−w) rank-five units, and a high row at least w rank-six units. These follow by direct substitution in w·C(13,r)/C(13,w−1), with r=5 and 6 respectively, by immediate lower-shadow antichains. Therefore the cross-shadow constraint is K8(6x+3D)+7y+E≤1716, and similarly after complement. K8 is the one-step upper-shadow lower bound as in Euler's proof.

Enumerate two distinct mark types p,q from the one-coordinate frontier and multiplicities k,13−k. Each of the three pair types has its own choices of intersection size (a,b); the same pair type can take different (a,b) at different pairs. Apply the named degree ledger, the unmarked bound above, and the inherited coarse high bill. That leaves 244 profiles. The seven subsets of corrected high cost columns on both shores leave 62. The seven subsets of Weil's independent low cost columns on both shores leave 22.

For each pair and each common (a,b), record six slack coordinates on each shore: three for the high-side shadow (ordinary slice, two single-name slices combined, double-name slice) and three for the low-side shadow in the same order. All are rescaled to thirty-fifths. It suffices to combine *two* of these twelve slacks with nonnegative integral coefficients: for a pair, maximize the linear combination over that pair's same (a,b), then sum the maxima over pairs. The demands are the sum of the appropriately weighted lower bounds. For high rows the coordinatewise lower bound is (2030E,1400E,525(y−E)); this is the tangent through the weight-seven and weight-eight entries of each convex cost. For low rows it is 35D(44,140,50), following Weil. The complement exchanges D and E. For 21 profiles a two-coordinate test fails: 16 fail from combining high 11 and low singles in the original view, three from original and complementary high 11, and two from the original high singles and high 11. Pair choices cannot change between the two terms of the combination. The replay also carries optional pair-moment constraints, but none is needed for the emitted certificates.

The last profile has twelve coordinates of mark (40,58) and one of (98,0), with x=y=98, D=E=10. Independently, any coordinate common to all low rows can be removed from each, leaving a low crown on twelve coordinates of maximum weight five. Its rank-four lower shadow has at least 5x+4D sites (each weight-four row has at least nine sites by the chain count and weight three has at least thirteen). But rank four has only 495 sites, and 5·98+4·10=530. The same argument may be applied on the complementary shore. This is Littlewood's exceptional-coordinate obstruction.

## Standalone replay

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
const old=[],keep=[];for(const [x,y,P,l,u,v,w] of frontier(196).filter(([x,y])=>x<=185&&y<=185&&10*(2860-15*y)>=348*x-5*x*x&&10*(2860-15*x)>=348*y-5*y*y)){
 const Q=P.map(p=>P.map(q=>{const M=choices(x,y,p,q);if(!M.length)return null;const a=M.map(t=>t[0]),b=M.map(t=>t[1]);return [Math.min(...a),Math.max(...a),Math.min(...b),Math.max(...b)];}));
 for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){if(!Q[i][j])continue;const [a,b]=P[i],[c,d]=P[j];for(let k=1;k<13;k++){
 const h=13-k,U=k*a+h*c,V=k*b+h*d,D=6*x-U,E=V-7*y;if(U<l||U>u||V<v||V>w||(k>1&&!Q[i][i])||(h>1&&!Q[j][j]))continue;
 const Z=Q[i][j],A=Q[i][i]??[0,0,0,0],B=Q[j][j]??[0,0,0,0];
 function ok(p,q,M){return M[0]<=5*p&&M[1]>=5*p-D&&M[2]<=6*q+E&&M[3]>=6*q;}
 if(!ok(a,b,A.map((t,p)=>(k-1)*t+h*Z[p]))||!ok(c,d,B.map((t,p)=>(h-1)*t+k*Z[p])))continue;
 if(K8[6*x+3*D]+7*y+E>1716||K8[6*y+3*E]+7*x+D>1716)continue;
 const R=Array.from({length:13},(_,n)=>n<k?P[i]:P[j]),T=R.map(([a,b])=>[y-b,x-a]);
 if(![7,15].every(j=>bill(x,y,R,j)>=686*E&&bill(y,x,T,j)>=686*D))continue;old.push([x,y,a,b,c,d,k]);
 if([1,2,3,4,5,6,7].every(j=>5*bill(x,y,R,masks[j])>=price(y,E,j)&&5*bill(y,x,T,masks[j])>=price(x,D,j)))keep.push([x,y,a,b,c,d,k]);
 }}}
 
const inv=(f,b)=>{let l=-1,h=f.length;while(l+1<h){const z=(l+h)>>1;if(f[z]<=b)l=z;else h=z;}return l;};
function boundsA(x,y,i,j,k,l,a,b){
 let A0=6*x-5*(i+k)+4*a,A1=5*i-4*a,A2=5*k-4*a,A3=4*a;
 let B0=7*y-6*(j+l)+5*b,B1=6*j-5*b,B2=6*l-5*b,B3=Math.ceil(30*b/7);
 return [Math.min(inv(V5,462-B0),462-B1,462-B2)-A0,Math.min(inv(V4,462-B1),330-B3)-A1,Math.min(inv(V4,462-B2),330-B3)-A2,inv(V3,330-B3)-A3];
}

function lowBill(x,y,R,D){for(let mask=1;mask<8;mask++){let S=0;for(let i=0;i<13;i++)for(let j=i+1;j<13;j++){const [u,s]=R[i],[v,t]=R[j];S+=Math.max(...choices(x,y,R[i],R[j]).map(([a,b])=>{const z=boundsA(x,y,u,s,v,t,a,b);return (mask&1?z[0]:0)+(mask&2?z[1]+z[2]:0)+(mask&4?z[3]:0);}));}if(S<D*((mask&1?44:0)+(mask&2?140:0)+(mask&4?50:0)))return false;}return true;}
function joint(x,y,p,q,n){
 const [u,s]=p,[v,t]=q;const co=([a,b])=>[y-b,x-a];
 function z(x,y,[i,j],[k,l],a,b){const A0=6*x-5*(i+k)+4*a,A1=5*i-4*a,A2=5*k-4*a,A3=4*a;
 const lo=boundsA(x,y,i,j,k,l,a,b);
 return [7*(462-V5[A0]-(7*y-6*(j+l)+5*b)),7*(924-Math.max(A0,V4[A1])-Math.max(A0,V4[A2])-6*(j+l)+10*b),7*(330-Math.max(A1,A2,V3[A3]))-30*b].map(x=>5*x).concat([lo[0],lo[1]+lo[2],lo[3]].map(x=>35*x));}
 return [n,choices(x,y,p,q).map(([a,b])=>[...z(x,y,p,q,a,b),...z(y,x,co(p),co(q),y-s-t+b,x-u-v+a),a,-a,b,-b])];
}
function run(x,y,a,b,c,d,k){const h=13-k,p=[a,b],q=[c,d],D=6*x-k*a-h*c,E=k*b+h*d-7*y;
 if((a===x&&5*x+4*D>495)||(c===x&&5*x+4*D>495)||(b===0&&5*y+4*E>495)||(d===0&&5*y+4*E>495))return "star";
 const hi=(s,e)=>[2030*e,1400*e,525*(s-e)],lo=(d)=>[44*d,140*d,50*d].map(x=>35*x);
 const T=[...hi(y,E),...lo(D),...hi(x,D),...lo(E),15*x-5*D,-(15*x-5*D+Math.floor(D/2)),21*y+7*E,-(21*y+7*E+Math.floor(E/2))];
 const J=[joint(x,y,p,p,k*(k-1)/2),joint(x,y,p,q,k*h),joint(x,y,q,q,h*(h-1)/2)].filter(g=>g[0]);
 const types=[[1,1],[1,2],[2,1],[1,3],[3,1],[1,5],[5,1],[2,3],[3,2],[1,7],[7,1],[1,10],[10,1],[1,30],[30,1],[1,70],[70,1],[1,210],[210,1],[1,350],[350,1],[1,700],[700,1],[1,1050],[1050,1],[1,1400],[1400,1],[1,2100],[2100,1]];
 for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)for(let [r,s] of types){if(J.reduce((S,[n,Q])=>S+n*Math.max(...Q.map(z=>r*z[i]+s*z[j])),0)<r*T[i]+s*T[j])return [i,j,r,s];}return null;
}
if(old.length!==244||keep.length!==62)throw Error("two-type frontiers");
const after=keep.filter(([x,y,a,b,c,d,k])=>{const R=Array.from({length:13},(_,n)=>n<k?[a,b]:[c,d]),T=R.map(([u,s])=>[y-s,x-u]);return lowBill(x,y,R,6*x-k*a-(13-k)*c)&&lowBill(y,x,T,k*b+(13-k)*d-7*y);});
if(after.length!==22)throw Error("low frontier");
const certs=after.map(t=>[t,run(...t)]);
if(certs.some(t=>!t[1]))throw Error("surviving two-type profile");
console.log(certs);
```
