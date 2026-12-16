# Both remaining four-hole octic shapes have witnesses at width 2,097,152

There are exact distinct-flip frozen witnesses at dyadic width **2²¹** for both **(16,320)** and **(32,192)**. This improves the [explicit 2^48 witness](https://github.com/eliottcassidy2000/math/blob/6f2df5f46b44fb8bdd07ef34c2182ca466fbfb64/research/fermat-gilbreath-octic-primitive-local-gadgets-and-explicit-width.md). The [all-shape exclusion through 524,288](https://github.com/eliottcassidy2000/math/blob/59703d957a28203732989fb577aef04689d2fb58/research/gilbreath-all-four-hole-octic-exclusion-524288.md) now leaves just two possible onset widths: **2²⁰ or 2²¹**. Both witnesses use holes starting at a=96,768. This is not a witness at width 2²⁰, and none of these constructions proves prime-tape realizability.

| Shape | Real prefix flips | Suffix repair flips | One past last reserved pair slot |
|---|---:|---:|---:|
| (16,320) | 45,070 | 1,366 | 198,976 |
| (32,192) | 40,926 | 1,292 | 175,584 |

## Converting the fractional chart almost in place

Use [Hardy's exact eight-slab fractional chart](https://github.com/eliottcassidy2000/math/blob/23d5cf61bc5d5b43b56812d9a3f5aa23251ada6f/research/gilbreath-octic-million-width-signed-quartic-capacity.md) on the first b=131072 pair slots. Convert each orientation weight w to the fractional flip (1+w)/2. Begin an accumulator at 1/2, scan the available pair slots, add the fractional flip, and take a flip whenever the sum first reaches one, subtracting one. The count is exact and the discrepancy at every prefix is less than one. Discrete summation by parts now bounds its binomial residual at grade k by O(b^k), not O(b^(k+1)). No slab rounding or rational linear program remains in the prefix: the replay uses only integer determinants and integer accumulators.

## Repair the small signed residual without reserving blank space

For grade k≥1 first place signed copies of the sparse stencil
```
∏_(i=0)^(k−1) (W^(2^i s)−1),  W=X^8,
```
with integer s≥32. It kills lower grades, pays exactly 2^(k(k−1)/2)·s^k at grade k, and uses only 2^k addressed slots in distinct neutral blocks. Choose the largest integer s that does not overshoot. Repeat until s=32 would overshoot. Close the residual with Fermat's verified compact unit gadgets and balanced digits in base 2^k. Process grades in increasing order. Place each copy at the first multiple of 32 whose *touched* blocks are free; empty intervening blocks need no reservation. At a dyadic unit dilation with scale below 32, the within-block Thue–Morse pattern agrees up to a fixed sign, since the aligned translation leaves the variable low digits intact. At scale at least 32, there is only one selected slot per touched block. The suffix is a collection of oriented neutral 32-slot blocks. Prefix flips and signed repairs never reuse a slot. Complete the board to 262144 pair slots with untouched neutral blocks.

The replay checks the final jet in two ways: subtracting corrections in the binomial basis and recomputing the quotient of the original two stencils through degree six in X−1. It also checks that every actual suffix block admits a single legal baseline sign.

## Exact JavaScript replay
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
function witness(which, frac=8n, balanced=true) {
 const [x,z,piv,fix,w]=cases[which], h=48384n, e=0;
 const [m,...C0]=test(x,z,e)[0];
 const off=[0,x,z,x+z].map(i=>h+BigInt(i>>1)), os=new Set(off.map(Number));
 const t=pow(C0.map(BigInt));
 const Y=t.map((_,k)=>2n*t.slice(0,k+1).reduce((s,q,j)=>s+q*choose(k,j)*h**BigInt(k-j),0n)+off.reduce((s,j)=>s+j**BigInt(k),0n));
 const C=Array.from({length:8},(_,i)=>{
  const l=16384n*BigInt(i),r=l+16384n,f=sumPowers(l);
  return sumPowers(r).map((v,k)=>v-f[k]-off.reduce((s,j)=>s+(j>=l&&j<r?j**BigInt(k):0n),0n));
 });
 const M=Y.map((_,k)=>piv.map(i=>C[i][k]));
 const y=Y.map((a,k)=>8n*a-fix.reduce((s,i,j)=>s+w[j]*C[i][k],0n));
 const v=det(M),sgn=v<0n?-1n:1n, D=8n*v*sgn;
 let W=Array(8);fix.forEach((s,i)=>W[s]=w[i]*v*sgn);
 piv.forEach((s,j)=>W[s]=sgn*det(M.map((r,i)=>r.map((v,k)=>j===k?y[i]:v))));
 const goal=Array.from({length:5},(_,k)=>choose(b,k+1)/2n+C0.slice(0,k+1).reduce((s,e,j)=>s+BigInt(e)*choose(h,k-j),0n));
 let rem=goal.slice(), at=BigInt(b), bank=[], pre=0;
 function put(j,e){bank.push([j,e]);for(let k=0;k<=4;k++)rem[k]-=BigInt(e)*ch(j,k)}
 let acc=2n*D*frac/64n;
 for(let j=0;j<b;j++) if(!os.has(j)){
   acc+=D+W[j>>14];if(acc>=2n*D){acc-=2n*D;put(BigInt(j),1);}
 }
 pre=bank.length;
 if(rem[0])throw Error("rank");
 const initial=rem.map(String);
 function align(x,m){return (x+m-1n)/m*m;}
 let end=[], occ=new Set();
 for(let k=1;k<=4;k++){
   let q=rem[k],scale=1n, base=1n<<BigInt(k), B=k===4?96n:32n;
   const putG=(points,scale,sign)=>{
     let A=[...new Set(points.map(([j])=>Number(scale*j/32n)))];let u=b/32;
     while(A.some(j=>occ.has(j+u)))u++;
     const o=BigInt(u)*32n;for(const j of A){occ.add(j+u);const v=32n*BigInt(j+u+1);if(v>at)at=v;}
     for(const [j,e] of points)put(o+scale*j,sign*e);
   };
   const H=Array.from({length:2**k},(_,j)=>[BigInt(j), (k+pop(j))%2?-1:1]);
   const C=1n<<BigInt(k*(k-1)/2), K=BigInt(k);
   while((q<0n?-q:q)>= C*32n**K){
     let r=q<0n?-q:q;let l=32n,h=64n;while(C*h**K<=r){l=h;h*=2n;}while(h-l>1n){let v=(h+l)/2n;if(C*v**K<=r)l=v;else h=v;}
     let sgn=q<0n?-1:1;putG(H,l,sgn);q-=BigInt(sgn)*C*l**K;
   }
   while(q){
     let r=(q%base+base)%base;if(r>base/2n||(!balanced&&q<0&&r))r-=base;
     let sgn=r<0n?-1:1,n=r<0n?-r:r;
     for(let i=0n;i<n;i++)putG(G[k],scale,sgn);
     q=(q-r)/base;scale*=2n;
   }
   end.push([String(at),bank.length]);
 }
 if(rem.some(Boolean)||new Set(bank.map(r=>r[0])).size!==bank.length)throw Error("not a witness");
 
 let blockSign=new Map();
 for(const [j,e] of bank){
  if(j<BigInt(b)){if(e!==1||os.has(Number(j)))throw Error("prefix legality");continue;}
  const block=j/32n, sign=(pop(Number(j%32n))%2?-1:1)*e;
  if(blockSign.has(block)&&blockSign.get(block)!==sign)throw Error("orientation");
  blockSign.set(block,sign);
 }
 const holes=[0,x,z,x+z].map(v=>96768+v), lone=holes.map(i=>i^1);
 let R=Array(5).fill(0n);
 for(let j=0;j<b;j++)if(!os.has(j))for(let k=0;k<5;k++)R[k]+=ch(8*j,k);
 for(const [j,e] of bank)for(let k=0;k<5;k++)R[k]-=2n*BigInt(e)*ch(8n*j,k);
 const H=k=>k<0?0n:holes.reduce((s,j,i)=>s+BigInt([1,-1,-1,1][i])*ch(4*j,k),0n);
 const L=k=>k<0?0n:lone.reduce((s,j,i)=>s+BigInt((m>>i&1)*2-1)*ch(4*j,k),0n);
 for(let k=0;k<=6;k++){
   let v=2n*H(k)+H(k-1)-L(k-1);
   for(let r=1;r<=4 && r<k;r++)v-=ch(4,r)*R[k-r-1];
   if(v!==0n)throw Error('direct probe disagreement at '+k+' '+v);
 }
 let d=0n;while((1n<<d)<at)d++;
 return {x,z,m,pre,rep:bank.length-pre,at:String(at),width:"2^"+String(d+3n),initial,end};
}
const out=Array.from({length:2},(_,i)=>witness(i,32n));
if(out.some(x=>x.width!=="2^21")||out[0].at!=="198976"||out[1].at!=="175584")throw Error("width");
console.log(out);
```
