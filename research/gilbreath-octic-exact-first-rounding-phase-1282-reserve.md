# Tuning the rounding phase removes the first-moment bank from both octics

Both frozen octic witnesses at width 2²⁰ now close with **1,282 reserved pair slots each** and **514 / 548 repair toggles**, improving the prior [1,368-slot and 582 / 574-toggle replay](https://github.com/eliottcassidy2000/math/blob/ca0f0ddf7570e352a9d3c123175109e222ad7b91/research/gilbreath-octic-direct-low-bits-1368-reserve.md). Neither witness reserves a first-moment switch at all. Both keep their old reversal counts (45,070 / 40,926) and pass the direct original probe check through degree eight.

The change is to treat the starting accumulator as a selectable rounding phase rather than always using 1/2. For cumulative fractional masses Fⱼ in ordered free slots, the first j slots pick exactly floor(Fⱼ+phase) sites whenever 0≤phase<1. The total stays fixed because its fractional sum is integral. Increasing phase makes each selected ordinal site move only left, so the rounded first moment is monotone. Binary-search the phase for an exact first moment. It can jump over targets, especially with several densities fixed at small denominators. A small rational perturbation to the three fixed densities separates enough simultaneous thresholds; after perturbing them, the other five densities are solved anew by exact integer determinants.

| Shape | Seed | Phase numerator over 2³⁰ | First residual before repairs | Repair toggles |
|---|---:|---:|---:|---:|
| (16,320) | 11 | 537468927 | 0 | 514 |
| (32,192) | 5 | 537710847 | 0 | 548 |

The grade-two through grade-four binary caps now stop at exponents 24, 38 and 52. The replay uses the same direct low-bit masks and one-orientation higher switches, but no grade-one masks. Search was only used to find the two fractions and seeds. The replay below uses exact integers throughout and checks both the Newton sums and the original polynomial. This is a smaller finite frozen construction, not a minimality claim or a prime-gap realization.

```js
const kmax=4;
function choose(n,k){n=BigInt(n);let r=1n;for(let j=1n;j<=k;j++)r=r*(n-j+1n)/j;return r}
const U=Array.from({length:5},(_,j)=>{let f=[1n,0n,0n,0n,0n];for(let q=0;q<j;q++){f=f.map((_,k)=>f.slice(0,k).reduce((s,c,l)=>s+c*choose(8,k-l),0n))}return f})
function test(x,z,e,report=false){
 const holes=[e,e+x,e+z,e+x+z], hs=new Set(holes);
 const lone=holes.map(i=>i^1).filter(i=>!hs.has(i));
 const touched=[...new Set([...holes,...lone])];
 const C=Array.from({length:7},(_,k)=>touched.reduce((s,i)=>s+BigInt(1-2*(i%2))*choose(4*i,k),0n));
 const A=Array.from({length:7},(_,k)=>holes.reduce((s,i,j)=>s+BigInt([1,-1,-1,1][j])*choose(4*i,k),0n));
 const vals=[];
 for(let m=0;m<1<<lone.length;m++){
  if(m.toString(2).replaceAll("0","").length!==lone.length/2)continue;
  const B=C.map((a,k)=>a+lone.reduce((s,i,j)=>s+BigInt((m>>j&1)*2-1)*choose(4*i,k),0n));
  const H=A.map((a,k)=>2n*a+(k===0?0n:A[k-1]-B[k-1]));
  if(H[0]||H[1])throw Error("zero");
  const c=[];
  for(let j=0;j<=4;j++){
    let v=-H[j+2];
    for(let l=0;l<j;l++)for(let p=0;p<=Math.min(3,j-l);p++)v-=2n*choose(4,p+1)*c[l]*U[l][j-p];
    let d=8n*U[j][j];
    if(v%d)break;
    c.push(v/d);
  }
  if(c.length===5)vals.push([m,...c.map(String)]);
 }
 return vals
}
const b=131072, abs=z=>z<0n?-z:z;
const pow=([n,s,q,u,v])=>[n,s,2n*q+s,6n*u+6n*q+s,24n*v+36n*u+14n*q+s];
function sumPowers(n){
 const s=n*(n-1n)/2n;
 return [n,s,n*(n-1n)*(2n*n-1n)/6n,s*s,
  (n-1n)*n*(2n*n-1n)*(3n*n*n-3n*n-1n)/30n];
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
for(let i=0;i<=4;i++){
 const jet=Array.from({length:5},(_,k)=>G[i].reduce((s,[j,e])=>s+BigInt(e)*ch(j,k),0n));if(jet[i]===-1n)G[i]=G[i].map(([j,e])=>[j,-e]);else if(jet[i]!==1n)throw Error(String(jet));if(jet.slice(0,i).some(Boolean))throw Error("jet");
}


const cases=[
 [16,320,[0,1,5,6,7],[2,3,4],[-6n,-6n,-6n]],
 [32,192,[0,1,2,5,7],[3,4,6],[-7n,-7n,7n]]
];
function close(which, phase=32n, caps=[14,14,13,13], seed=0,verify=true) {
 const [x,z,piv,fix,w]=cases[which], h=48384n, K=8n*(1n<<24n), w2=w.map((p,j)=>p*(1n<<24n)+BigInt((seed+1)*(173+j*43)));
 const [m,...C0]=test(x,z,0)[0];
 const off=[0,x,z,x+z].map(i=>Number(h)+(i>>1)), hole=new Set(off);
 const goal=Array.from({length:5},(_,k)=>choose(b,k+1)/2n+C0.slice(0,k+1).reduce((s,e,j)=>s+BigInt(e)*choose(h,k-j),0n));
 const reserved=new Set(off), init=new Set(), gadget={}, O=[null,[1],[1,4],[1,2,4],[1,2,4,32]], extra=[0,0,1,1,2];
 function ker(d){let points=[[0,1]];for(let x of d)points=points.flatMap(([j,e])=>[[j,-e],[j+x,e]]);return points}
const LOW={"4.2":[[0,-1],[1,1],[2,1],[3,-1],[7,1],[9,-1],[10,-1],[13,1],[14,1],[15,-1],[18,-1],[19,1],[22,1],[23,-1],[26,1],[27,-1],[28,-1],[29,1]],"4.4":[[0,1],[1,-1],[4,-1],[6,1],[12,1],[13,-1],[16,1],[17,-1],[19,-1],[20,1],[385,1],[386,-1],[388,-1],[389,1],[392,-1],[393,1],[399,1],[401,-1],[404,-1],[405,1]],"4.8":[[0,1],[1,-1],[4,-1],[6,1],[12,1],[13,-1],[16,1],[17,-1],[19,-1],[20,1],[381,1],[382,-1],[384,-1],[385,1],[388,-1],[389,1],[395,1],[397,-1],[400,-1],[401,1]],"4.16":[[86,1],[230,1],[50,1],[266,1],[14,1],[302,1],[6,1],[310,1],[88,-1],[228,-1],[40,-1],[276,-1],[28,-1],[288,-1],[0,-1],[316,-1]],"4.32":[[0,1],[1,-1],[3,-1],[4,1],[7,-1],[8,1],[14,1],[16,-1],[19,-1],[20,1],[32,-1],[33,1],[35,1],[36,-1],[39,1],[40,-1],[46,-1],[48,1],[51,1],[52,-1]],"2.1":[[0,1],[1,-1],[3,-1],[5,1],[6,1],[7,-1]],"3.2":[[0,-1],[4,1],[8,1],[17,-1],[24,-1],[31,1],[43,1],[45,-1]],"3.4":[[0,1],[1,-1],[7,-1],[9,1],[23,1],[26,-1],[28,-1],[30,1]],"3.1":[[0,-1],[1,1],[3,1],[4,-1],[7,1],[8,-1],[14,-1],[16,1],[19,1],[20,-1]],"4.1":[[43,1],[115,1],[25,1],[133,1],[7,1],[151,1],[3,1],[155,1],[44,-1],[114,-1],[20,-1],[138,-1],[14,-1],[144,-1],[0,-1],[158,-1]],"2.2":[[0,1],[1,-1],[2,-1],[3,1]]};
for(let k=4;k>=1;k--)for(let d=caps[k-1];d>=0;d--){
const m=k*(k-1)/2,q=Math.floor((d-m)/k),r=(d-m)%k;
const stem=d>=m?ker(Array.from({length:k},(_,i)=>2**(q+i+(i>=k-r)))):LOW[k+"."+2**d];
const J=Array.from({length:k+1},(_,m)=>stem.reduce((s,[j,e])=>s+BigInt(e)*ch(j,m),0n));
if(J[k]!==2n**BigInt(d)||J.slice(0,k).some(Boolean)||new Set(stem.map(([j])=>j)).size!==stem.length)throw Error("bad stem");
const width=Math.max(...stem.map(([j])=>j)),sg=d%2?-1:1;if(width>=b)return {bad:"width"};
let pos=(seed*(17+k+d)+37*sg+3700)%(b-width),tries=0;
while(stem.some(([j])=>reserved.has(j+pos))){pos=(pos+1)%(b-width);if(++tries>=b-width)return {bad:"packing"};}
const plan=stem.map(([j,e])=>[j+pos,e*sg]);gadget[[k,d]]=plan;for(let [j,e] of plan){reserved.add(j);if(e<0)init.add(j);}
}
 let C=Array.from({length:8},(_,i)=>{const l=BigInt(i)*16384n,r=l+16384n,f=sumPowers(l);return sumPowers(r).map((v,k)=>v-f[k]);});
 let Y=pow(goal);
 for(let j of reserved){const J=BigInt(j);for(let k=0;k<=4;k++){const v=J**BigInt(k);C[j>>14][k]-=v;if(init.has(j))Y[k]-=v;}}
 const M=Y.map((_,k)=>piv.map(i=>C[i][k]));
 const y=Y.map((a,k)=>2n*K*a-fix.reduce((s,i,j)=>s+(K+w2[j])*C[i][k],0n));
 const v=det(M),sgn=v<0n?-1n:1n, D=2n*K*v*sgn;
 let W=Array(8);fix.forEach((s,i)=>W[s]=(K+w2[i])*v*sgn);
 piv.forEach((s,j)=>W[s]=sgn*det(M.map((r,i)=>r.map((v,k)=>j===k?y[i]:v))));
 if(!D||W.some(w=>w<=0n||w>=D))return {bad:"fractional"};
 let acc=D*phase/(1n<<30n), selected=new Set(init), rem=goal.slice();
 function put(j,e){if(e===1){if(selected.has(j))throw Error("repeat +");selected.add(j)}else{if(!selected.delete(j))throw Error("repeat -");}
  for(let k=0;k<=4;k++)rem[k]-=BigInt(e)*ch(j,k)}
 for(let j of init)for(let k=0;k<=4;k++)rem[k]-=ch(j,k);
 for(let j=0;j<b;j++)if(!reserved.has(j)){
   acc+=W[j>>14];if(acc>=D){acc-=D;put(j,1);}
 }
 let pre=rem.map(String), repairs=0,used=[];
 if(rem[0])throw Error('rank');
for(let k=1;k<=4;k++){
let q=rem[k],begin=String(q),entries=0;
for(let d=0;q;d++){if(d>caps[k-1])return {bad:k,d,begin,pre,used};
const r=(q&1n)*BigInt(d%2?-1:1);if(r){for(let [j,e] of gadget[[k,d]]){put(j,e);repairs++;}entries++;}q=(q-r)/2n;
}used.push([k,begin,entries]);
}
 if(rem.some(Boolean)||[...selected].some(j=>j<0||j>=b||hole.has(j)))throw Error("cert");
 // Directly check coefficients after removal of the fixed double zero.
 if(verify){
 const H0=[0,x,z,x+z].map(j=>j+96768),L0=H0.map(j=>j^1);
 let R=Array(5).fill(0n);
 for(let j=0;j<b;j++)if(!hole.has(j))for(let k=0;k<5;k++)R[k]+=(selected.has(j)?-1n:1n)*ch(8*j,k);
 const H=k=>k<0?0n:H0.reduce((s,j,i)=>s+BigInt([1,-1,-1,1][i])*ch(4*j,k),0n);
 const L=k=>k<0?0n:L0.reduce((s,j,i)=>s+BigInt((m>>i&1)*2-1)*ch(4*j,k),0n);
 for(let k=0;k<=6;k++){
  let v=2n*H(k)+H(k-1)-L(k-1);
  for(let r=1;r<=4&&r<k;r++)v-=ch(4,r)*R[k-r-1];
  if(v)throw Error('direct mismatch');
 }
 }
 return {x,z,m,phase:String(phase),seed,caps,reserved:reserved.size,pre,used,repairs,flips:selected.size};
}

const found=[close(0,537468927n,[-1,24,38,52],11,true),close(1,537710847n,[-1,24,38,52],5,true)];
for(let i=0;i<2;i++){const g=found[i];if(g.reserved!==1282||g.pre[1]!=="0"||g.used[0][2]!==0||g.repairs!==[514,548][i]||g.flips!==[45070,40926][i])throw Error("certificate");}
console.log(found);

```
