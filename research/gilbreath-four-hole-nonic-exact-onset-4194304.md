# Exact four-hole nonic onset: 4,194,304

The first dyadic width at which the minimum-sign four-missing-block frozen model cancels every degree through nine is **2^22**. The [all-shape exclusion through 2^21](https://github.com/eliottcassidy2000/math/blob/f8f6c0eb9c41ee7df2bddd36e7e152e6e8b4146c/research/littlewood-gilbreath-four-hole-nonic-exclusion-through-2097152.md) supplies the lower bound. The exact witness below has gap shape **(1,16384)**, even first hole **387072**, and **196607 distinct reversed full pairs**. There are no lone partners because each of the two adjacent hole couples occupies one whole pair. This concerns frozen polynomial probes, not actual prime-gap signs.

## The sixth coordinate, with exact reserve and refit

Extend the [reserve–refit–round octic construction](https://github.com/eliottcassidy2000/math/blob/f8736bc27803322ec083e7a79225940966aab380/research/gilbreath-four-hole-octic-exact-onset-1048576.md) to six binomial moments. For a primitive grade-five stencil, take the difference of two translated copies of the verified primitive grade-four stencil at lag 97, and subtract a separate such difference at lag 96. The first five jet coordinates are zero, and the sixth is 97−96=1. The four copies sit in disjoint intervals. For higher balanced digits, use the five-step Prouhet product with strides proportional to (1,2,4,8,16); its leading coefficient is 2^10.

Reserve the signed switches first, then refit **six moments on sixteen slabs**. To stay strictly inside the fractional box, use the minimum-norm correction about half occupancy subject to the six equations, pinning an offending slab at 1% or 99% and resolving. The exact solver pins slabs 6, 5, and 7, all at 1%. Cumulative rounding and the preinstalled disjoint digit switches then repair the integer residual with just **6452 toggled positions**. The replay verifies every physical selection, all six integer moments, and independently the first eight Taylor coefficients of the original quotient after removing the fixed double zero.

```js
const kmax=5;
function choose(n,k){n=BigInt(n);let r=1n;for(let j=1n;j<=k;j++)r=r*(n-j+1n)/j;return r}
const U=Array.from({length:6},(_,j)=>{let f=[1n,0n,0n,0n,0n,0n];for(let q=0;q<j;q++){f=f.map((_,k)=>f.slice(0,k).reduce((s,c,l)=>s+c*choose(8,k-l),0n))}return f})
function test(x,z,e,report=false){
 const holes=[e,e+x,e+z,e+x+z], hs=new Set(holes);
 const lone=holes.map(i=>i^1).filter(i=>!hs.has(i));
 const touched=[...new Set([...holes,...lone])];
 const C=Array.from({length:8},(_,k)=>touched.reduce((s,i)=>s+BigInt(1-2*(i%2))*choose(4*i,k),0n));
 const A=Array.from({length:8},(_,k)=>holes.reduce((s,i,j)=>s+BigInt([1,-1,-1,1][j])*choose(4*i,k),0n));
 const vals=[];
 for(let m=0;m<1<<lone.length;m++){
  if(m.toString(2).replaceAll("0","").length!==lone.length/2)continue;
  const B=C.map((a,k)=>a+lone.reduce((s,i,j)=>s+BigInt((m>>j&1)*2-1)*choose(4*i,k),0n));
  const H=A.map((a,k)=>2n*a+(k===0?0n:A[k-1]-B[k-1]));
  if(H[0]||H[1])throw Error("zero");
  const c=[];
  for(let j=0;j<=5;j++){
    let v=-H[j+2];
    for(let l=0;l<j;l++)for(let p=0;p<=Math.min(3,j-l);p++)v-=2n*choose(4,p+1)*c[l]*U[l][j-p];
    let d=8n*U[j][j];
    if(v%d)break;
    c.push(v/d);
  }
  if(c.length===6)vals.push([m,...c.map(String)]);
 }
 return vals
}
const b=524288, abs=z=>z<0n?-z:z;
const pow=([n,s,q,u,v,w])=>[n,s,2n*q+s,6n*u+6n*q+s,24n*v+36n*u+14n*q+s,120n*w+240n*v+150n*u+30n*q+s];
function sumPowers(n){
 const s=n*(n-1n)/2n;
 return [n,s,n*(n-1n)*(2n*n-1n)/6n,s*s,
  (n-1n)*n*(2n*n-1n)*(3n*n*n-3n*n-1n)/30n,(n-1n)**2n*n*n*(2n*n*n-2n*n-1n)/12n];
}
function det(a){
 let d=1n,sign=1n,m=a.map(row=>row.slice());
 for(let j=0;j<m.length-1;j++){
  let i=j;while(i<m.length&&!m[i][j])i++;
  if(i===m.length)return 0n;
  if(i!==j){[m[i],m[j]]=[m[j],m[i]];sign=-sign;}
  const p=m[j][j];
  for(let k=j+1;k<m.length;k++)
   for(let l=j+1;l<m.length;l++){
    const v=p*m[k][l]-m[k][j]*m[j][l];
    if(v%d)throw Error("fraction-free division");
    m[k][l]=v/d;
   }
  for(let k=j+1;k<m.length;k++)m[k][j]=0n;
  d=p;
 }
 return sign*m.at(-1).at(-1);
}

const ch=(n,k)=>{let a=1n;n=BigInt(n);for(let i=1n;i<=k;i++)a=a*(n+1n-i)/i;return a;};
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function gadget(a,b,shift=0,sgn=1){let t=[];for(let j=0;j<32;j++)if(((j<16?a:b)>>(j%16))&1)t.push([BigInt(j+shift),sgn*(pop(j)%2?-1:1)]);return t;}
const G=[[[0n,1]],gadget(3,0),gadget(940,0),gadget(13443,3132),[...gadget(6787,21340),...gadget(43900,13775,32,-1),...gadget(41011,12380,64)]];
G.push([...G[4].flatMap(([j,e])=>[[j,e],[j+96n,-e]]),...G[4].flatMap(([j,e])=>[[j+256n,-e],[j+353n,e]])]);
for(let i=0;i<=5;i++){
 const jet=Array.from({length:6},(_,k)=>G[i].reduce((s,[j,e])=>s+BigInt(e)*ch(j,k),0n));if(jet[i]===-1n)G[i]=G[i].map(([j,e])=>[j,-e]);else if(jet[i]!==1n)throw Error(String(jet));if(jet.slice(0,i).some(Boolean))throw Error("jet");
}


const cases=[
 [16,320,[0,1,5,6,7],[2,3,4],[-6n,-6n,-6n]],
 [32,192,[0,1,2,5,7],[3,4,6],[-7n,-7n,7n]]
];
function close(h,n,e,x,z,phase=32n,caps=[18,17,17,15,16],seed=0) {
 h=BigInt(h);
 const dd=test(x,z,e)[n];if(!dd)return {bad:"type"};
 const [m,...C0]=dd;
 const off=[0,x,z,x+z].map(i=>Number(h)+((i+e)>>1)),hole=new Set(off);
 const goal=Array.from({length:6},(_,k)=>choose(b,k+1)/2n+C0.slice(0,k+1).reduce((s,e,j)=>s+BigInt(e)*choose(h,k-j),0n));
 const reserved=new Set(off), init=new Set(), gadget={}, O=[null,[1],[1,4],[1,2,4],[1,2,4,32],[1,2,4,8,16]], extra=[0,0,1,1,2,2];
 function ker(d){let points=[[0,1]];for(let x of d)points=points.flatMap(([j,e])=>[[j,-e],[j+x,e]]);return points}
 for(let k=5;k>=1;k--)for(let d=caps[k-1];d>=0;d--){
   const f=2**d;
   const stem=d>=extra[k]?ker(O[k]).map(([a,s])=>[a*2**(d-extra[k]),s]):G[k].map(([a,s])=>[f*Number(a),s]);
   if(stem.reduce((s,[j,e])=>s+BigInt(e)*ch(j,k),0n)!==BigInt(f)**BigInt(k))throw Error("delta");
   const A=Math.max(...stem.map(a=>a[0])), num=(1<<k)>>1;
   for(let sign of [-1,1]){
     let off=(seed*(17+k+d)+37*sign+3700)%(b-A), list=[];
     for(let i=0;i<num;i++){
       let n=0;while(stem.some(([j])=>reserved.has(j+off))){off=(off+1)%(b-A);if(++n>=b-A)return;}
       const plan=stem.map(([j,e])=>[j+off,e*sign]);list.push(plan);
       for(let [j,e] of plan){reserved.add(j);if(e<0)init.add(j);}
       off=(off+1)%(b-A);
     }
     gadget[[k,d,sign]]=list;
   }
 }
 let C=Array.from({length:16},(_,i)=>{const l=BigInt(i)*32768n,r=l+32768n,f=sumPowers(l);return sumPowers(r).map((v,k)=>v-f[k]);});
 let Y=pow(goal);
 for(let j of reserved){const J=BigInt(j);for(let k=0;k<=5;k++){const v=J**BigInt(k);C[j>>15][k]-=v;if(init.has(j))Y[k]-=v;}}
 let D,W, selectedFix, fixed=new Map();
 for(let iteration=0;iteration<=10;iteration++){
 const free=Array.from({length:16},(_,i)=>i).filter(i=>!fixed.has(i));
 const M=Y.map((_,k)=>Y.map((_,j)=>free.reduce((s,t)=>s+C[t][k]*C[t][j],0n)));
 const y=Y.map((v,k)=>100n*v-C.reduce((s,c,j)=>s+(fixed.get(j)??50n)*c[k],0n));
 const raw=det(M);if(!raw)break;const sg=raw<0n?-1n:1n, dv=sg*raw;
 const V=y.map((_,j)=>sg*det(M.map((r,i)=>r.map((p,k)=>k===j?y[i]:p))));
 D=100n*dv;W=C.map((c,i)=>fixed.has(i)?fixed.get(i)*dv:50n*dv+c.reduce((s,v,k)=>s+v*V[k],0n));
 if(W.every(w=>w>0n&&w<D)){selectedFix=[...fixed].map(([i,v])=>[i,String(v)]);break;}
 let j=-1, hi=0n;for(const i of free){let z=W[i]<0n?-W[i]:W[i]-D;if(z>hi||j<0&&(W[i]===0n||W[i]===D)){hi=z;j=i;}}
 if(j<0)break;fixed.set(j,W[j]<D/2n?1n:99n);
 }
 if(!selectedFix)return {bad:"fractional"};
 let acc=D*phase/64n, selected=new Set(init), rem=goal.slice();
 function put(j,e){if(e===1){if(selected.has(j))throw Error("repeat +");selected.add(j)}else{if(!selected.delete(j))throw Error("repeat -");}
  for(let k=0;k<=5;k++)rem[k]-=BigInt(e)*ch(j,k)}
 for(let j of init)for(let k=0;k<=5;k++)rem[k]-=ch(j,k);
 for(let j=0;j<b;j++)if(!reserved.has(j)){
   acc+=W[j>>15];if(acc>=D){acc-=D;put(j,1);}
 }
 let pre=rem.map(String), repairs=0,used=[];
 if(rem[0])throw Error('rank');
 for(let k=1;k<=5;k++){
   let q=rem[k], base=1n<<BigInt(k), begin=String(q), entries=0;
   for(let d=0;q;d++){
     if(d>caps[k-1])return {bad:k,d,pre,begin,rem:rem.map(String),used};
     let r=(q%base+base)%base;if(r>base/2n||(r===base/2n&&q<0n))r-=base;
     let sgn=r<0n?-1:1,num=Number(r<0n?-r:r);
     const B=gadget[[k,d,sgn]];
     for(let t=0;t<num;t++){for(const [j,e] of B[t]){put(j,e);repairs++;}entries++;}
     q=(q-r)/base;
   }
   used.push([k,begin,entries]);
 }
 if(rem.some(Boolean)||[...selected].some(j=>j<0||j>=b||hole.has(j)))throw Error("cert");
 // Directly check coefficients after removal of the fixed double zero.
 const H0=[0,x,z,x+z].map(j=>j+Number(2n*h)+e),L0=H0.map(j=>j^1).filter(j=>!H0.includes(j));
 let R=Array(6).fill(0n);
 for(let j=0;j<b;j++)if(!hole.has(j))for(let k=0;k<6;k++)R[k]+=(selected.has(j)?-1n:1n)*ch(8*j,k);
 const H=k=>k<0?0n:H0.reduce((s,j,i)=>s+BigInt([1,-1,-1,1][i])*ch(4*j,k),0n);
 const L=k=>k<0?0n:L0.reduce((s,j,i)=>s+BigInt((m>>i&1)*2-1)*ch(4*j,k),0n);
 for(let k=0;k<=7;k++){
  let v=2n*H(k)+H(k-1)-L(k-1);
  for(let r=1;r<=4&&r<k;r++)v-=ch(4,r)*R[k-r-1];
  if(v)throw Error('direct mismatch');
 }
 return {x,z,e,h:String(h),selectedFix,m,phase:String(phase),seed,caps,reserved:reserved.size,pre,used,repairs,flips:selected.size};
}

const v=close(193536,0,0,1,16384,32n,[18,17,17,15,16],0);
if(v?.flips!==196607||v.repairs!==6452||v.reserved!==33750||
   v.pre.join()!=="0,137,113428489,14947518338324,1392738009179534318,108979232024253863043073")
 throw Error("witness mismatch");
console.log(v);
```
