# Thirteen-wheel crown capacity is at most 195

The full mixed-weight two-directed-difference compiler has capacity **166–195**, improving the [196 upper bound](https://github.com/eliottcassidy2000/math/blob/23701cc2fe947ab11f8b168e3f2cea5a05d07edb/research/gilbreath-thirteen-wheel-capacity-196-joint-shadow-surplus.md). A row family is a subset family on thirteen points with both directed differences at least two for each pair of distinct rows. The known 166-row construction is unchanged. This does not prove a statement about actual prime-gap rows.

## One named point records *which* rows paid the deficit

Use the split and disjoint-shadow tests from [Euler's two-coordinate proof](https://github.com/eliottcassidy2000/math/blob/e4b3805525927ef04a32564db7436d5310f91188/research/gilbreath-thirteen-wheel-capacity-197-two-coordinate-shadow.md). There are x low rows of sizes 2…6 and y high rows of sizes 7…11. Let D=6x−U, E=V−7y, where U and V are their total degrees.

The global chain lifts to ranks five and six contribute at least 6x+3D and 7y+E. Indeed a row of weight w contributes w C(13,r)/C(13,w−1) at target rank r; the low contributions by weight are 198, 49½, 18, 9, 6, and the high contributions are 7, 8, 12, 24, 66. Apply the upper-shadow bound before and after complementing. The resulting integer degree restriction prunes the multiset search.

At one named point let i,j be the row incidences and let d,e be the respective low deficit and high excess **on rows containing that point**. The two A lower bounds and two B lower bounds, in order of absence and presence at the name, are
```
A0 = 6x−5i + ceil((10D−7d)/5)
A1 = 5i + 4d
B0 = 7y−6j + ceil((14E−13e)/6)
B1 = 6j.
```
For A0, a low deficit unit costs at least 2 when the row misses the name and 3/5 when it contains the name. For A1 a unit on a row containing the name costs at least 4. For B0 a high excess unit costs at least 7/3 when it misses the name and 1/6 when it contains the name. These constants follow by substituting the five weights on each shore in the chain factors C(12,r−s)/C(12,w−1−s), multiplied by w−s when the row hits the slice pattern exactly; all are attained at sizes 5 and 8 as applicable. Run the same tests on the complement, which replaces (i,j,d,e,D,E) by (y−j,x−i,E−e,D−d,E,D). Thus a coordinate can use only a small list of pairs (d,e), not different values for the two views.

For a low weight inventory the required sum of the d coordinates is Σ w(6−w). For a high inventory, the required sum of the e coordinates is Σ w(w−7). Enumerate weight inventories consistent with D,E and the exact global chain bounds. Keep a candidate only when its thirteen lists admit both totals **in the same choice**, via a two-dimensional reachable-sum calculation. The rank-four defect bound from the [198 proof](https://github.com/eliottcassidy2000/math/blob/ce95dd63782a9aac6ab9ff0d908c3416f0130830/research/gilbreath-thirteen-wheel-capacity-198-named-cross-deficit.md) is also checked, keeping its smaller-row term.

Before that last test the replay uses the following conservative high-shadow tariff on every named pair: the totals needed in the 00, 10+01, 11 groups, in sevenths, are respectively 406E, 280E, 105(y−E). Bounds for any sum of groups follow by addition. Maximize the slack for that sum over the original jointly admissible pair overlaps. The corrected chain contribution table in thirty-fifths, by weights 7…11, is
```
  0       0    525
2030   1400      0
6090   7560    900
15855 25830   5850
47495 88550  26400
```
The one-extra-name term has denominator C(11,w−1−s) when the slice has s names. In particular ordinary weight-seven rows have no extra 10+01 cost. The three simpler requirements above follow entrywise. Independently maximizing each pair remains a relaxation.

## Exact final check

Of 529,234 coordinate multisets reaching the degree frontier, 334,189 survive the previous pair degree ledger, 111,290 the conservative tariff, and **58** the one-name inventory test. All 58 have x=y=98 and i+j=98 at every name.

* Thirteen have a name in every low row and no high row, with D≤1. At least 97 low six-sets contain it. Removing the name gives five-sets on twelve points with no common four-set. At most four can contain any fixed triple, since their remaining pairs must be disjoint. Counting triples gives at most C(12,3)·4/C(5,3)=88 such five-sets.
* The other 45 have (D,E)=(0,0) or (1,1). In the latter case the only nonordinary rows have weights 5 and 8. Place their named incidences, identifying coordinates with equal degree pairs for the enumeration. The two exceptional rows share at most three points by the directed-difference condition. For every named pair, substitute the **exact** immediate-shadow contributions of these two rows into the four inequalities, and do the same under complement. For ordinary weight-seven rows the 11 contribution is exactly 5 in the chain lower bound. Across 81,656 inequivalent placements (including empty placements for the uniform-weight case), every placement already has a named pair with no admissible overlap. No intersection assignment or actual family is left.

A larger family would contain a 196-row subfamily, so the exclusion gives the stated upper bound.

## Standalone JavaScript replay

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
 return A1<V4.length&&A2<V4.length&&Math.max(A0,V4[A1])+B1<=462&&Math.max(A0,V4[A2])+B2<=462&&Math.max(A1,A2,V3[4*(a-(i===1&&k===1&&j===0&&l===0&&a===1?1:0))])+Math.ceil(30*b/7)<=330;
}
function choices(x,y,[i,j],[k,l]){
 const Z=[];
 for(let a=Math.max(0,i+k-x);a<=Math.min(i,k);a++)for(let b=Math.max(0,j+l-y);b<=Math.min(j,l);b++)
 if(ck(x,y,i,j,k,l,a,b)&&ck(y,x,y-j,x-i,y-l,x-k,y-j-l+b,x-i-k+a))Z.push([a,b]);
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
function price(x,y,u,v) {
 const k=[x,y,...u,...v].join(),o=cache.get(k);if(o)return o;
 const [i,j]=u,[k0,l]=v;let r=Array(8).fill(-Infinity);
 for(const [a,b] of choices(x,y,u,v)){
 let A0=6*x-5*(i+k0)+4*a,A1=5*i-4*a,A2=5*k0-4*a,A3=4*(a-(i===1&&k0===1&&j===0&&l===0&&a===1?1:0));
 let z=[7*(462-V5[A0]-(7*y-6*(j+l)+5*b)),7*(924-Math.max(A0,V4[A1])-Math.max(A0,V4[A2])-(6*(j+l)-10*b)),7*(330-Math.max(A1,A2,V3[A3]))-30*b];
 for(let m=1;m<8;m++){let v0=0;for(let s=0;s<3;s++)if(m>>s&1)v0+=z[s];r[m]=Math.max(r[m],v0);}
 }
 cache.set(k,r);return r;
}
function keep(x,y,R,D){
 let sum=Array(8).fill(0);
 for(let i=0;i<13;i++)for(let j=i+1;j<13;j++){
 let r=price(x,y,R[i],R[j]);for(let m=1;m<8;m++)sum[m]+=r[m];
 }
 for(let m=1;m<8;m++){
 let need=((m&1?406:0)+(m&2?280:0))*D+(m&4?105*(y-D):0);
 if(sum[m]<need)return false;
 }return true;
}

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

function bumped(base,w,r,m,t){
 let s=(t&1)+(t>>1),k=(m&1)+(m>>1);if((m&t)!==t||k-s>1)return base;
 let num=(k===s?w-s:1)*C(11,r-s),den=C(11,w-1-s);
 let old=k>s?1:r===5?6-s:7-s;
 return base-old+Math.floor((num+den-1)/den);
}
const pc=new Map;
function opts(u,v,D){
 const key=[D,...u,...v].join();if(pc.has(key))return pc.get(key);
 const [i,j,d,e]=u,[k,l,f,g]=v;
 function pass(i,j,k,l,a,b,d,e,f,g){
 let aa=[588-5*(i+k)+4*a,5*i-4*a,5*k-4*a,4*a],bb=[686-6*(j+l)+5*b,6*j-5*b,6*l-5*b,5*b];
 if(D) for(let t=0;t<4;t++){aa[t]=bumped(aa[t],5,5,d+2*f,t);bb[t]=bumped(bb[t],8,6,e+2*g,t);}
 return (V5[aa[0]]??Infinity)+bb[0]<=462&&Math.max(aa[0],V4[aa[1]]??Infinity)+bb[1]<=462&&Math.max(aa[0],V4[aa[2]]??Infinity)+bb[2]<=462&&Math.max(aa[1],aa[2],V3[aa[3]]??Infinity)+bb[3]<=330;
 }
 let z=choices(98,98,[i,j],[k,l]).filter(([a,b])=>pass(i,j,k,l,a,b,d,e,f,g)&&pass(98-j,98-i,98-l,98-k,98-j-l+b,98-i-k+a,1-e,1-d,1-g,1-f));
 pc.set(key,z);return z;
}
function find(R,D){
 let n=0, q=0, R0=[];
 function test(){
   n++;const Q=R0.map((u,i)=>R0.slice(i+1).map(v=>opts(u,v,D)));
   if(Q.some(r=>r.some(z=>!z.length)))return false;q++;
   let changed=true;
   while(changed){
     changed=false;
     for(let i=0;i<13;i++){
       let mins=[],maxs=[],ts=[5*R0[i][0]-R0[i][2],6*R0[i][1]+R0[i][3]],ks=[];
       for(let j=0;j<13;j++)if(j!==i){let u=Math.min(i,j),v=Math.max(i,j)-u-1,z=Q[u][v];ks.push([u,v]);mins.push([Math.min(...z.map(x=>x[0])),Math.min(...z.map(x=>x[1]))]);maxs.push([Math.max(...z.map(x=>x[0])),Math.max(...z.map(x=>x[1]))]);}
       let mn=[0,0],mx=[0,0];for(let k=0;k<12;k++)for(let s=0;s<2;s++){mn[s]+=mins[k][s];mx[s]+=maxs[k][s];}
       if(ts.some((t,s)=>t<mn[s]||t>mx[s]))return false;
       for(let k=0;k<12;k++){let [u,v]=ks[k],z=Q[u][v],t=z.filter(x=>ts.every((a,s)=>mn[s]-mins[k][s]+x[s]<=a&&mx[s]-maxs[k][s]+x[s]>=a));if(!t.length)return false;if(t.length<z.length){changed=true;Q[u][v]=t;}}
     }
   }
   return true;
 }
 let W=[];
 function rec(i,a,b,c,last){
   if(i===13){if(a===0&&b===0&&c<=3&&test())W.push(R0.slice());return;}
   let same=i&&R[i].join()===R[i-1].join();
   for(let h=same?last:0;h<4;h++){let d=h&1,e=h>>1;if(a-d<0||b-e<0||a-d>12-i||b-e>12-i||c+d*e>3)continue;R0.push([...R[i],d,e]);rec(i+1,a-d,b-e,c+d*e,h);R0.pop();}
 }
 rec(0,5*D,8*D,0,0);return [n,q,W];
}
const t=196,F=frontier(t).filter(([x,y])=>x<=185&&y<=185&&10*(2860-15*y)>=348*x-5*x*x&&10*(2860-15*x)>=348*y-5*y*y);
let glob=[],total=0,nn=0;
for(const args of F){const [n,g]=sweep(...args);const [x,y]=args;const H=g.filter(([x,y,U,V,R])=>keep(x,y,R,V-7*y)&&keep(y,x,R.map(([a,b])=>[y-b,x-a]),6*x-U));nn+=n;total+=g.length;glob.push(...H);}

const W1=glob.filter(q=>price1(...q)===3);
if(nn!==529234||total!==334189||glob.length!==111290||W1.length!==58) throw Error("census "+[nn,total,glob.length,W1.length]);
const tot=[0,0,0];
for(const [x,y,U,V,R] of W1){
 const D=6*x-U,E=V-7*y;
 if(x!==98||y!==98||R.some(([i,j])=>i+j!==98))throw Error("profile");
 if(R.some(([i,j])=>i===98&&j===0)){if(D>1)throw Error("extreme");tot[0]++;continue;}
 if(D!==E||D>1)throw Error("inventory");
 const [n,q,w]=find(R,D);tot[1]+=n;tot[2]+=q;
 if(w.length)throw Error("survivor");
}
if(tot.join()!=="13,81656,0")throw Error(tot);
console.log({nn,total,pairTariff:glob.length,oneNameLedger:W1.length,extreme:tot[0],placements:tot[1],localPass:tot[2]});

```
