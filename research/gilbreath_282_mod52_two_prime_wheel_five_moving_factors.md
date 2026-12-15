# Both 7 and 11 can be dropped from the mod-52 282-gap certificate

The [four-anchor mod-52 chart](https://github.com/eliottcassidy2000/math/blob/0c24f45f9f0e38cd88d5b3c2b2ba181b806b1f58/research/gilbreath-282-mod52-drop-seven.md) needs neither of the two extra uniform exclusions. Keep the exact same anchors, ordered residues and guard, and exclude only multiples of **3 and 5**. All **184,320** increasing lifts pass the old 30-cell guard on the observed strip. There are exactly two depth-235 rows: the original hot row (115,200 lifts) and the already-cold row (69,120). All are cold at depth 245 there. The old optimum remains 30 because the enlarged fiber contains the actual prime row and introduces no new folded row.

## Five factors and their moving supports

The increasing-quotient count produces 2 left lifts and 92,160 right ones. Split the varying source slots into the following five groups, relative to the prime 436273291 after the 282 gap.

| Slots | Number of local words | Latest first reset |
|---|---:|---:|
| −21 | 2 | 34 |
| 25–28, 36–41, 43 | 120 | Some remain distinct at depth 245 |
| 105–107 | 4 | 56 |
| 155, 157–159 | 8 | 41 |
| 203–204, 209, 220, 230 | 24 | 31 |

All other labels are fixed. Each whole lift determines one tuple; the product of the five projection sizes is exactly 184,320, proving every tuple occurs without assuming independence.

Fold the 158 projected words separately against the reference at all other slots. The [moving-support test](https://github.com/eliottcassidy2000/math/blob/88c026fb3ba30a27dee2de69a4a5db5b315ff7f4/research/gilbreath_248_twelve_wheel_checks_moving_support_gluing.md) shows that no gate meets deviations from two groups, at any depth through this certificate. At depth 235 only the second group can still change the row. Its 120 local words split 75/45, so multiply by the other groups' product 1,536 to get the exact row counts. The replay verifies safety on the unchanged reference and each possible second-group row. Alternate source labels need not be prime. This is a finite arithmetic certificate, not a uniform 282-gap or depth-245 cap.

## Replay (Node.js)

```js
const P=436273291,lo=P-12000,hi=P+12000,z=new Uint8Array(hi-lo+1);
for(let d=2;d*d<=hi;d++){let prime=true;for(let k=2;k*k<=d;k++)if(d%k===0){prime=false;break;}if(prime)for(let k=Math.max(d*d,Math.ceil(lo/d)*d);k<=hi;k+=d)z[k-lo]=1;}
const ps=[]; for(let i=lo;i<=hi;i++)if(!z[i-lo])ps.push(i);
const k=ps.indexOf(P);
const fold=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
function lifts(T,M,W,cap=3000){
 const n=T.length-1,r=[T[0]];for(let i=1;i<=n;i++)r.push(r[i-1]+1+(T[i]-T[i-1]-1)%M);
 const K=(T[n]-r[n])/M, C=Array.from({length:n+1},()=>new Int32Array(K+1));C[n][K]=1;
 for(let i=n-1;i>=0;i--){let s=0;for(let j=K;j>=0;j--){s=Math.min(cap+1,s+C[i+1][j]);if(W.every(p=>(r[i]+M*j)%p!==0))C[i][j]=s;}}
 const B=[];if(C[0][0]<=cap)go(1,0,[T[0]]);function go(i,v,A){if(i>n){B.push(A.slice());return;}for(let j=v;j<=K;j++)if(C[i][j]){A.push(r[i]+M*j);go(i+1,j,A);A.pop();}}
 return {n:C[0][0],K,B};
}
const left=ps.slice(k-22,k),right=ps.slice(k,k+247),whole=left.concat(right),ref=[whole];for(let d=1;d<=235;d++)ref.push(fold(ref.at(-1)));
const same=(a,b)=>a.every((v,i)=>v===b[i]);


const G=j=>j===220?1:j>=222&&j<=223?2:j>=226&&j<=228?2:j>=232&&j<=240?10:0;
const run=Q=>{
 let a=Int32Array.from(Q),b=new Int32Array(a.length),n=a.length, report, hot=[];
 for(let d=0;d<=245;d++){
  if(d>=235){
   const v=d-235;
   if(v===0)report=a.subarray(0,n).join(",");
   for(let i=0;i<n;i++)if(a[i]>4){
    const j=213+v+i;hot.push([j,v]);
    if((v>=G(j)&&v<=Math.max(G(j),G(j-1)))||d===245)throw Error("hot tested cell");
   }
  }
  for(let i=0;i<n-1;i++)b[i]=Math.abs(a[i+1]-a[i]);n--;[a,b]=[b,a];
 }
 return {report,hot};
};

const L=lifts(left,52,[3,5],100000).B,R=lifts(right,52,[3,5],100000).B;
const coords=[[-21],[25,26,27,28,36,37,38,39,40,41,43],[105,106,107],[155,157,158,159],[203,204,209,220,230]];
const groups=coords.map((ids,i)=>[...new Map((i?R:L).map(x=>{let u=ids.map(j=>x[i?j:j+22]);return [u.join(),u]})).values()]);
const small=(i,u)=>{let X=whole.slice();for(let j=0;j<u.length;j++)X[coords[i][j]+22]=u[j];return X;};
const base=[whole];for(let d=1;d<=245;d++)base.push(fold(base.at(-1)));
const E=groups.map((G,j)=>{
 let B=base.map(x=>new Uint8Array(x.length)),live=[];
 for(const u of G){let X=small(j,u),t=0;for(;t<=245;t++){let found=false;for(let i=0;i<X.length;i++)if(X[i]!==base[t][i]){found=true;B[t][i]=1;}if(!found)break;X=fold(X);}live.push(t);}
 return {B,reset:Math.max(...live)};
});
const collisions=[];for(let a=0;a<E.length;a++)for(let b=a+1;b<E.length;b++){
 let js=[];for(let d=0;d<245;d++)for(let i=0;i<E[a].B[d].length-1;i++)if((E[a].B[d][i]||E[a].B[d][i+1])&&(E[b].B[d][i]||E[b].B[d][i+1])){js.push([d,i-22]);break;} 
 if(js.length)collisions.push([a,b,js[0],js.at(-1),js.length]);}
if(String(groups.map(x=>x.length))!=="2,120,4,8,24"||L.length*R.length!==184320||collisions.length)throw Error("product or collision");
const mobile = (X,i)=>X.some(v=>v[i]!==X[0][i]);
for (let i=0;i<left.length;i++)if(mobile(L,i)!==coords[0].includes(i-22))throw Error("left support");
for (let i=0;i<right.length;i++)if(mobile(R,i)!==coords.slice(1).some(C=>C.includes(i)))throw Error("right support");
if(groups.reduce((a,b)=>a*b.length,1)!==L.length*R.length)throw Error("not a product");
const H=new Map();for(const u of groups[1]){const x=small(1,u),r=run(x);H.set(r.report,(H.get(r.report)??0)+1);}
for(let j=0;j<groups.length;j++)for(const u of groups[j])run(small(j,u));
if(collisions.length)throw Error("collision");
const num=new Map([...H].map(([key,n])=>[key,n*groups.reduce((z,u,i)=>i===1?z:z*u.length,1)]));
if(num.size!==2||num.get(base[235].join(","))!==115200||num.get([...num.keys()].find(k=>k!==base[235].join(",")))!==69120)throw Error("row count");
console.log(Object.fromEntries(num));

```
