# A named star recovers the second weight moment of a thirteen-wheel crown

**The corrected uniform-size-196 exclusion has a local-to-global proof.** The corrected ordinary-row tariff leaves three coordinate-uniform profiles. Charge both shores at every named star, then use its recovered second moment to constrain the full inventory. This excludes all three. It does not lower the unrestricted 166–196 bracket or give a theorem about actual prime rows.

## Starting point

Use the [pair slices and degree ledger](https://github.com/eliottcassidy2000/math/blob/23701cc2fe947ab11f8b168e3f2cea5a05d07edb/research/gilbreath-thirteen-wheel-capacity-196-joint-shadow-surplus.md) and [Gauss's ordinary-row tariff](https://github.com/eliottcassidy2000/math/blob/5bd161771827e81aa6e4be35e924e7407ed9d620/research/gauss-gilbreath-crown-ordinary-row-shadow-and-uniform-196.md), with the [one-extra-name correction](https://app.slack.com/archives/C0CR5PHT4LR/p1797453971650019): deleting an extra named element leaves w−1−t unnamed elements, not w−2−t. The corrected tariff alone leaves (95,101;43,55), (96,100;43,55), and (98,98;44,54), with notation (shore sizes; uniform degrees). The whole-board columns (00,10+01,11), in thirty-fifths of a shadow, are (0,0,525), (2030,1400,0), (6090,7560,900), (15855,25830,5850), (47495,88550,26400), for w=7,…,11.

## Feed the local charge back into the inventory

Fix coordinate i as the first name in all twelve incident pairs. For a high row of weight w, with f indicating membership of i, w−f of the second names are inside that row and 12−w+f are outside. Thus in each of the four slices its twelve-pair charge is computable from (w,f) using the same chain weights. The eight resulting functions (four slices, two f values) are discrete-convex in w=7,…,11, checked using integer second differences in the replay.

If j_i high rows contain i and b_ij high rows contain both i and j, then the high excess inside the star is d_i = sum_(j≠i) b_ij − 6j_i. The outside group has excess E−d_i, where E=V−7y. The two local bills are minimized separately by balancing each group's row weights. Check all eight budgets (four per shore) against the **same** twelve pair overlaps. Uniform degrees make those overlaps exchangeable, so enumerate multisets.

Every bank then satisfies the feedback equation
`sum_i d_i = sum_high_rows w(w−7) = 8E + sum_high_rows (w−7)(w−8)`.
Sum the star's permitted extrema over coordinates. Retain only whole-board inventories whose second moment falls in that interval, and check them against the corrected whole-board tariff. The count is:
```
profile          degree-legal stars     paying both shores     complement inventories     original inventories
95,101;43,55           714                       0                        –                         –
96,100;43,55         39369                       3                       12 → 0                   45 → 0
98,98;44,54          26625                      27                       20 → 0                   20 → 0
```
The star test is a relaxation and need not exhibit a single globally consistent bank. For a nonuniform profile the same feedback survives: compute a separate allowed interval at each name, sum, and filter inventories. It is not necessary to fit the stars to one another to obtain a valid exclusion.

## Exact JavaScript replay for the three corrected survivors

Star slacks are in sevenths, multiplied by twenty when compared against local chain weights. Whole-board bills are in thirty-fifths.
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

function localExact20(w,m,f){let z=0;for(let g=0;g<2;g++){const h=f+2*g,t=f+g,n=g?w-f:12-w+f;
for(let s=0;s<4;s++)if(m>>s&1){const r=(s&1)+(s>>1);if((h&s)!==s||t-r>1)continue;
const num=140*n*C(11,6-r)*(t>r?1:w-r),den=C(11,w-1-r);
if(num%den)throw Error('denominator '+[w,m,f,h,s,num,den]);
const base=t>r?7:r===2?30:7*(7-r);
z+=num/den-20*n*base;
}}return z;}function sl(x,y,u,s,v,t,a,b){
let A0=6*x-5*(u+v)+4*a,A1=5*u-4*a,A2=5*v-4*a,A3=4*(a-(u===1&&v===1&&s===0&&t===0&&a===1?1:0));
return [7*(462-V5[A0]-(7*y-6*(s+t)+5*b)),7*(462-Math.max(A0,V4[A1])-(6*s-5*b)),7*(462-Math.max(A0,V4[A2])-(6*t-5*b)),7*(330-Math.max(A1,A2,V3[A3]))-30*b];
}
function need(q,d,m,f){if(d<0||d>4*q)return Infinity;if(!q)return 0;
let k=Math.floor(d/q),r=d%q;return (q-r)*localExact20(7+k,m,f)+(r?r*localExact20(8+k,m,f):0);}
function uni(x,y,u,s) {
let X=6*x-13*u,Y=13*s-7*y,sc=x-u,uc=y-s;
let V=choices(x,y,[u,s],[u,s]).map(([a,b])=>[a,b,...sl(x,y,u,s,u,s,a,b),...sl(y,x,uc,sc,uc,sc,y-2*s+b,x-2*u+a)]);
let cnt=0, ok=0,wit=[];
const M=[1,2,4,8];
let low=V.map(_=>0);
function rec(i,H,n){
if(i===V.length-1){
H=H.map((h,k)=>h+n*V[i][k]);low[i]=n;
let dx=H[0]+6*x-18*u,dy=H[1]-6*s;
if(Math.min(dx,X-dx,dy,Y-dy)<0)return;
cnt++;
for(let p=0;p<4;p++)if(H[p+2]*20<need(s,dy,M[p],1)+need(y-s,Y-dy,M[p],0)||H[p+6]*20<need(sc,dx,M[p],1)+need(x-sc,X-dx,M[p],0))return;
if(ok<100)wit.push([dx,dy,low.slice()]);ok++;return;
}
for(let z=0;z<=n;z++){low[i]=z;rec(i+1,H.map((h,k)=>h+z*V[i][k]),n-z);}
}
rec(0,Array(10).fill(0),12);return {cnt,ok,wit};
}function inv(y,E,dmin,dmax){
let out=[];
for(let z4=0;z4*4<=E;z4++)for(let z3=0;z4*4+z3*3<=E;z3++)for(let z2=0;z4*4+z3*3+z2*2<=E;z2++){
let z1=E-z4*4-z3*3-z2*2,z0=y-z1-z2-z3-z4;
let D=8*E+12*z4+6*z3+2*z2;if(z0>=0&&D>=dmin&&D<=dmax)out.push([z0,z1,z2,z3,z4]);}
return out;
}
function global(row,side,ws){
let [x,y,u,s]=row;
if(side)[x,y,u,s]=[y,x,y-s,x-u];
let R=Array.from({length:13},()=>[u,s]),rs=0;
let out=ws.filter(w=>[1,6,7,8,9,14,15].every(m=>5*bill(x,y,R,m)>=w.reduce((z,n,i)=>z+cost[i].reduce((q,z,j)=>q+((m & [1,6,8][j])?z:0),0)*n,0)));
return [ws.length,out.length,out.slice(0,5)];
}
const cost=[[0,0,525],[2030,1400,0],[6090,7560,900],[15855,25830,5850],[47495,88550,26400]];
const census=[];
for(const m of [1,2,4,8])for(const f of [0,1])for(let w=8;w<=10;w++)
 if(localExact20(w-1,m,f)+localExact20(w+1,m,f)<2*localExact20(w,m,f))throw Error('nonconvex');
for(const row of [[95,101,43,55],[96,100,43,55],[98,98,44,54]]){
 const [x,y,u,s]=row,D=6*x-13*u,E=13*s-7*y,O=uni(...row);
 if(!O.ok){census.push([row,O.cnt,0]);continue;}
 if(O.wit.length!==O.ok)throw Error('star list truncated');
 const span=f=>{const S=O.wit.map(w=>w[f]);return [13*Math.min(...S),13*Math.max(...S)];};
 const A=global(row,1,inv(x,D,...span(0))), B=global(row,0,inv(y,E,...span(1)));
 if(A[1]||B[1])throw Error('remaining inventory');
 census.push([row,O.cnt,O.ok,A[0],B[0]]);
}
const expected=[[[95,101,43,55],714,0],[[96,100,43,55],39369,3,12,45],[[98,98,44,54],26625,27,20,20]];
if(JSON.stringify(census)!==JSON.stringify(expected))throw Error(JSON.stringify(census));
console.log(census);

```
