# A 195-row crown needs at least three named degree types

**Result.** In the 13-point two-directed-difference compiler, any 195-row family must have at least three distinct ordered coordinate marks (low degree, high degree). The unrestricted capacity remains in [166,195], and this is not a result about actual prime rows.

Use [Hardy's full 196 exclusion and named-deficit ledger](https://github.com/eliottcassidy2000/math/blob/f3c847ab11b546c293a179300cf17b8e40e949ea/research/gilbreath-thirteen-wheel-capacity-195-named-deficit-ledger.md), [Euclid's central-weight theorem](https://github.com/eliottcassidy2000/math/blob/25cd615e03b95b77adbf14c8c25fb080653ac6cb/research/gilbreath-crown-puncture-four-forces-four-central-weights.md), and the [shared high/low support-function filter](https://github.com/eliottcassidy2000/math/blob/c6381e2f14cd25d84c9949568cb461df2374c6f9/research/gauss-gilbreath-crown-196-needs-three-degree-types.md). Euclid's result permits only weights 5, 6, 7, and 8 at 195. The enumeration up to the final step is even more permissive: Hardy's inventory search permits the outer weights.

## Replay counts and last obstruction

- Apply the original coordinate, pair-degree, global chain, and coarse high-shadow filters. There are 10 profiles with one mark type and 1,302 with exactly two. After the corrected high tariff and Hardy's same-coordinate inventory ledger those counts are 0 and 32.
- On these 32, apply Weil's independent low-shadow caps and then maximize a two-component linear combination of low/high slack at each named pair using its **same** intersection sizes. Include the original and complementary shores. Thirty-one fail; the only remaining type has x=97 and y=98, two marks (38,59), and eleven marks (46,52).
- Its low deficit is zero and its high excess is four. Euclid's central-weight theorem says that the four exceptional high rows are four eight-sets. For each of the eleven marks (46,52), Hardy's one-name inequalities require that the named coordinate belong to at least three of those eight-sets. These coordinates alone require 33 incidences, while the four rows provide just 32 **in total**. Hence the last type fails.

The last step is about the named exceptional rows, not a new pairwise shadow bound. Allowing a nine-set would change the weighted incidence total and would invalidate this shortcut. This is why the central-weight input matters.

## Standalone exact JavaScript replay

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
const M=new Map;
function side(x,y,i,j,D,E,d,e){
 const a0=6*x-5*i+Math.ceil((10*D-7*d)/5),a1=5*i+4*d;
 const b0=7*y-6*j+Math.ceil((14*E-13*e)/6),b1=6*j;
 return A[a0]+b0<=924&&Math.max(a0,B[a1])+b1<=792;
}
function coord(x,y,i,j,D,E){
 let k=[x,y,i,j,D,E].join(),v=M.get(k);if(v)return v;
 let f=[];
 for(let d=Math.max(0,D-4*(x-i));d<=Math.min(D,4*i);d++)for(let e=Math.max(0,E-4*(y-j));e<=Math.min(E,4*j);e++)
  if(side(x,y,i,j,D,E,d,e)&&side(y,x,y-j,x-i,E,D,E-e,D-d))f.push([d,e]);
 M.set(k,f);return f;
}
const histCache=new Map; function hist(x,y,D,E){ const k=[x,y,D,E].join();if(histCache.has(k))return histCache.get(k);
 let out=[];
 function h(n,D,lo){
   let t=[];function rec(k,left,list){if(k===1){if(left<=n-list.reduce((a,b)=>a+b,0)){let z=[left,...list.slice().reverse()];t.push(z);}return;}for(let i=0;k*i<=left;i++)rec(k-1,left-k*i,[...list,i]);} rec(4,D,[]);return t.map(z=>[z.reduce((a,b)=>a+b,0),z.reduce((s,n,i)=>s+(i+1)*(lo-i-1)*n,0),z.reduce((s,n,i)=>s+n*[3,12,43.5,192][i],0),z.reduce((s,n,i)=>s+n*[1,5,17,59][i],0)]);
 }
 for(let [z,d,a,b] of h(x,D,6)) for(let [w,e,c,f] of h(y,E,6)){
 if(!(K8[Math.ceil(6*x+a)]+7*y+f<=1716&&K8[Math.ceil(6*y+c)]+7*x+b<=1716))continue;
 if(10*(2860-15*y)<348*x-5*x*x+50*w||10*(2860-15*x)<348*y-5*y*y+50*z)continue;
 out.push([d,13*E-e]);
 }
 histCache.set(k,out);return out;
}
function price1(x,y,U,V,R){
 let D=6*x-U,E=V-7*y,F=R.map(([i,j])=>coord(x,y,i,j,D,E));if(F.some(x=>!x.length))return 0;
 const H=hist(x,y,D,E);if(!H.length)return 1;
 let reach=new Set([0]);for(const f of F){let r=new Set;for(const k of reach)for(const [d,e] of f)r.add(k+1000*d+e);reach=r;}
 return H.some(([d,e])=>reach.has(1000*d+e))?3:2;
}

const old=[],keep=[];for(const [x,y,P,l,u,v,w] of frontier(195).filter(([x,y])=>x<=185&&y<=185&&10*(2860-15*y)>=348*x-5*x*x&&10*(2860-15*x)>=348*y-5*y*y)){
 const Q=P.map(p=>P.map(q=>{const M=choices(x,y,p,q);if(!M.length)return null;const a=M.map(t=>t[0]),b=M.map(t=>t[1]);return [Math.min(...a),Math.max(...a),Math.min(...b),Math.max(...b)];}));
 for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){if(!Q[i][j])continue;const [a,b]=P[i],[c,d]=P[j];for(let k=1;k<13;k++){
 const h=13-k,U=k*a+h*c,V=k*b+h*d,D=6*x-U,E=V-7*y;if(U<l||U>u||V<v||V>w||(k>1&&!Q[i][i])||(h>1&&!Q[j][j]))continue;
 const Z=Q[i][j],A=Q[i][i]??[0,0,0,0],B=Q[j][j]??[0,0,0,0];
 function ok(p,q,M){return M[0]<=5*p&&M[1]>=5*p-D&&M[2]<=6*q+E&&M[3]>=6*q;}
 if(!ok(a,b,A.map((t,p)=>(k-1)*t+h*Z[p]))||!ok(c,d,B.map((t,p)=>(h-1)*t+k*Z[p])))continue;
 if(K8[6*x+3*D]+7*y+E>1716||K8[6*y+3*E]+7*x+D>1716)continue;
 const R=Array.from({length:13},(_,n)=>n<k?P[i]:P[j]),T=R.map(([a,b])=>[y-b,x-a]);
 if(![7,15].every(j=>bill(x,y,R,j)>=686*E&&bill(y,x,T,j)>=686*D))continue;old.push([x,y,a,b,c,d,k]);
 if([1,2,3,4,5,6,7].every(j=>5*bill(x,y,R,masks[j])>=price(y,E,j)&&5*bill(y,x,T,masks[j])>=price(x,D,j)))if(price1(x,y,U,V,R)===3)keep.push([x,y,a,b,c,d,k]);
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
const uniformOld=[],uniformKeep=[];

for(const [x,y,P,l,u,v,w] of frontier(195).filter(([x,y])=>x<=185&&y<=185&&10*(2860-15*y)>=348*x-5*x*x&&10*(2860-15*x)>=348*y-5*y*y))for(const p of P){const [a,b]=p,U=13*a,V=13*b,D=6*x-U,E=V-7*y;if(U<l||U>u||V<v||V>w)continue;const Q=choices(x,y,p,p);if(!Q.length)continue;
const aa=Q.map(q=>12*q[0]),bb=Q.map(q=>12*q[1]);if(Math.min(...aa)>5*a||Math.max(...aa)<5*a-D||Math.min(...bb)>6*b+E||Math.max(...bb)<6*b)continue;
if(K8[6*x+3*D]+7*y+E>1716||K8[6*y+3*E]+7*x+D>1716)continue;
 const R=Array.from({length:13},()=>p),Z=R.map(([a,b])=>[y-b,x-a]);if(![7,15].every(j=>bill(x,y,R,j)>=686*E&&bill(y,x,Z,j)>=686*D))continue;uniformOld.push([x,y,a,b]);if([1,2,3,4,5,6,7].every(j=>5*bill(x,y,R,masks[j])>=price(y,E,j)&&5*bill(y,x,Z,masks[j])>=price(x,D,j)))if(price1(x,y,U,V,R)===3)uniformKeep.push([x,y,a,b]);
}
if(uniformOld.length!==10||uniformKeep.length)throw Error("uniform census");
if(old.length!==1302||keep.length!==32)throw Error("two-type census");
const W=keep.filter(([x,y,a,b,c,d,k])=>{const R=Array.from({length:13},(_,n)=>n<k?[a,b]:[c,d]),T=R.map(([u,s])=>[y-s,x-u]);return lowBill(x,y,R,6*x-k*a-(13-k)*c)&&lowBill(y,x,T,k*b+(13-k)*d-7*y);});
if(W.length!==32)throw Error("low frontier");
const last=W.filter(t=>!run(...t));
if(JSON.stringify(last)!=="[[97,98,38,59,46,52,2]]")throw Error("shared-pair frontier");
if(Math.min(...coord(97,98,46,52,0,4).map(t=>t[1]))!==3||11*3<=8*4)throw Error("central-weight census");
console.log({uniformFirst:uniformOld.length,uniformRemaining:uniformKeep.length,twoTypesFirst:old.length,twoTypesNamed:keep.length,twoTypesShared:last.length,twoTypesRemaining:0});
```
