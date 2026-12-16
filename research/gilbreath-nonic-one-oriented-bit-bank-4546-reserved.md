# One oriented switch per bit cuts the exact nonic reserve to 4,546 sites

On the published width-2²² nonic chart with gaps (1,16,384), first hole 387,072, the prior [compact low-unit repair](https://github.com/eliottcassidy2000/math/blob/fec32a19f25e5a1eeec43e0ae300893bb7826f7f/research/gilbreath-optimal-quintic-sextic-septic-unit-nonic-reserve.md) reserved 24,022 sites, toggled 4,876, and finished with 196,607 flips. The construction below reserves **4,546**, including the two blocked sites, and toggles **1,850**. It ends at the same 196,607 selected slots and checks the original polynomial through degree nine. This is a smaller witness, not a global minimum.

## A signed bit bank does not need both orientations

For each grade, reserve one switch of weight ε_d 2^d for every binary place, with the signs ε_d alternating. Let N be the sum of 2^d at the negative places. Every integer in [−N, 2^(K+1)−1−N] is represented by a subset: write q+N in ordinary binary, use a positive switch when its bit is one and use a negative switch when its bit is zero. This keeps the all-zero correction as the empty subset and replaces two physical orientations with one. Alternation centers the available interval to within a constant factor of symmetric, rather than requiring a post-rounding change of the initialized signs.

For a grade k≥1 and d≥k(k−1)/2 use [literal dyadic place splitting](https://github.com/eliottcassidy2000/math/blob/b34c6ff7095efed6078baddbbcd5cd9a5fc8761d/research/heraclitus_gilbreath_octic_binary_digit_reserve_3096.md): split exponent d among k distinct powers of two. Their subset sums are distinct and their Prouhet product has the required leading coefficient. At the remaining low places use the compact unit, or take a difference of two separated lags of a grade-(k−1) unit, so its new coefficient is 2^d without reusing sites. Place all switches first, initialize the negative sites, refit the fractional slabs and then round as before. Just two slabs pin to 1% for this seed. Lower grades are never disturbed by later repairs.

The method saves reserved positions even if a chosen sign pattern increases the number of activations for some targets. Here it saves both. The signed-place reserve result generalizes as a discrete bank statement, but the exact input margin and physical footprints must be rechecked on each new chart.

## Exact replay
The polynomial verification below is retained from the [original nonic witness](https://github.com/eliottcassidy2000/math/blob/be348a57eb43b5e26ac2ff9fc7783aa925ab4f72/research/gilbreath-four-hole-nonic-exact-onset-4194304.md).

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
const A4=[[36,60,90,120],[43,67,77,123]].flatMap((a,i)=>a.flatMap(j=>[[BigInt(123-j),1-2*i],[BigInt(123+j),1-2*i]]));
G[4]=A4;
G[5]=A4.flatMap(([j,e])=>[[j+1n,e],[j,-e]]);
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
 const signAt=(k,d)=>((d+k+seed)%2)?-1:1;
 function stemAt(k,d){
  const p=k*(k-1)/2,n=d-p;
  if(n>=0){const a=Math.floor(n/k),r=n%k;return ker(Array.from({length:k},(_,i)=>2**(a+i+(i>=k-r?1:0))));}
  if(!d)return G[k].map(([j,e])=>[Number(j),e]);
  const Q=G[k-1].map(([j,e])=>[Number(j),e]), B=1+Math.max(...Q.map(x=>x[0])), s=2**d;
  if(s>=B)return Q.flatMap(([j,e])=>[[j+s,e],[j,-e]]);
  return Q.flatMap(([j,e])=>[[j+B+s,e],[j,-e],[j+2*B+s,e],[j+3*B+s,-e]]);
 }
 for(let k=5;k>=1;k--)for(let d=caps[k-1];d>=0;d--){
   const stem=stemAt(k,d), sg=signAt(k,d);
   if(new Set(stem.map(s=>s[0])).size!==stem.length||stem.reduce((s,[j,e])=>s+BigInt(e)*ch(j,k),0n)!==1n<<BigInt(d)||Array.from({length:k},(_,i)=>stem.reduce((s,[j,e])=>s+BigInt(e)*ch(j,i),0n)).some(Boolean))throw Error(JSON.stringify({k,d,len:stem.length,dist:new Set(stem.map(x=>x[0])).size,v:String(stem.reduce((s,[j,e])=>s+BigInt(e)*ch(j,k),0n)),low:Array.from({length:k},(_,i)=>String(stem.reduce((s,[j,e])=>s+BigInt(e)*ch(j,i),0n)))}));
   const A=Math.max(...stem.map(a=>a[0]));if(A>=b)return {bad:"span",k,d,A};
   let off=(seed*(17+k+d)+37*sg+3700)%(b-A),it=0;
   while(stem.some(([j])=>reserved.has(j+off))){off=(off+1)%(b-A);if(++it>=b-A)return {bad:"placement",k,d,A};}
   const plan=stem.map(([j,e])=>[j+off,e*sg]);gadget[[k,d]]=plan;
   for(let [j,e] of plan){reserved.add(j);if(e<0)init.add(j);}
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
   let q=rem[k],begin=String(q),entries=0;
   for(let d=0;d<=caps[k-1];d++)if(signAt(k,d)<0)q+=1n<<BigInt(d);
   if(q<0||q>=1n<<BigInt(caps[k-1]+1))return {bad:"digit cap",k,begin,pre,used};
   for(let d=0;d<=caps[k-1];d++){
    const bit=Number((q>>BigInt(d))&1n);
    if(bit!==(signAt(k,d)<0?1:0)){for(const [j,e] of gadget[[k,d]]){put(j,e);repairs++;}entries++;}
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


const out=close(193536,0,0,1,16384,32n,[18,32,48,61,80],2);
if(out.reserved!==4546||out.repairs!==1850||out.flips!==196607)throw Error("certificate");
console.log(out);
```
