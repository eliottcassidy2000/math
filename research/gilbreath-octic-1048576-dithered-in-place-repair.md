# Exact four-hole octic onset: width 1,048,576

Independently of the [reserved-switch proof for both shapes](https://github.com/eliottcassidy2000/math/blob/f8736bc27803322ec083e7a79225940966aab380/research/gilbreath-four-hole-octic-exact-onset-1048576.md), there is a distinct-flip witness for shape (16,320) at width 2^20. Together with the [all-shape exclusion through 2^19](https://github.com/eliottcassidy2000/math/blob/59703d957a28203732989fb577aef04689d2fb58/research/gilbreath-all-four-hole-octic-exclusion-524288.md), this determines the first dyadic width in the minimum-sign four-hole frozen probe model. This does not realize the signs in an actual consecutive-prime tape.

## In-place moment repair

Start with the [fractional slab construction](https://github.com/eliottcassidy2000/math/blob/23d5cf61bc5d5b43b56812d9a3f5aa23251ada6f/research/gilbreath-octic-million-width-signed-quartic-capacity.md) shortened to 126976 pair slots, at half-address h=46872 (the exact replay computes it by proportional rounding). For each cumulative fractional prefix, choose floor or ceiling with a deterministic dither, bounded by the preceding integer total and that total plus one. The discrepancy stays below one, but rounding no longer locks the orientation into a rigid periodic word.

For grade k, a geometric Prouhet switch at stride s uses 2^k sites and changes the first surviving moment by 2^(k(k−1)/2)s^k. At each stride, intersect shifted bit masks of the rounded prefix to find a translation with precisely the required incoming orientations. Apply the switch there, not on a fresh suffix. Used sites are removed from the search masks, so the in-place switches cannot step on one another. Only the remaining small errors use the [neutral-block and primitive unit gadgets of the width-2^21 proof](https://github.com/eliottcassidy2000/math/blob/15a556869c3ce74709621c86a16e3112301bdd51/research/gilbreath-octic-two-shapes-width-2097152-rounded-prefix-sparse-repair.md). The reserve ends at pair slot 129376 (exclusive), below the available 131072, with 486 suffix flips.

Exact initial binomial errors are (0,17965,809828535,17603474496889,234540516532295656). The replay checks the final cardinalities, every suffix block's orientation, the distinct final selected sites, and independently the Taylor coefficients of the original probe through the required degree. The rounding seed selects which witness to build; no statistical assumption is involved.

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
let b=131072;const abs=z=>z<0n?-z:z;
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
function witness(which, frac=8n, bv=131072, hv=48384, free=null, balanced=true, seed=12345) {
 b=bv;const [x,z,piv,fix,ww]=cases[which], w=free??ww,h=BigInt(hv),e=0;
 const [m,...C0]=test(x,z,e)[0];
 const off=[0,x,z,x+z].map(i=>h+BigInt(i>>1)), os=new Set(off.map(Number));
 const t=pow(C0.map(BigInt));
 const Y=t.map((_,k)=>2n*t.slice(0,k+1).reduce((s,q,j)=>s+q*choose(k,j)*h**BigInt(k-j),0n)+off.reduce((s,j)=>s+j**BigInt(k),0n));
 const C=Array.from({length:8},(_,i)=>{
  const l=BigInt(b/8)*BigInt(i),r=l+BigInt(b/8),f=sumPowers(l);
  return sumPowers(r).map((v,k)=>v-f[k]-off.reduce((s,j)=>s+(j>=l&&j<r?j**BigInt(k):0n),0n));
 });
 const M=Y.map((_,k)=>piv.map(i=>C[i][k]));
 const y=Y.map((a,k)=>8n*a-fix.reduce((s,i,j)=>s+w[j]*C[i][k],0n));
 const v=det(M),sgn=v<0n?-1n:1n, D=8n*v*sgn;
 let W=Array(8);fix.forEach((s,i)=>W[s]=w[i]*v*sgn);
 piv.forEach((s,j)=>W[s]=sgn*det(M.map((r,i)=>r.map((v,k)=>j===k?y[i]:v))));
 const goal=Array.from({length:5},(_,k)=>choose(b,k+1)/2n+C0.slice(0,k+1).reduce((s,e,j)=>s+BigInt(e)*choose(h,k-j),0n));
 if(W.some(w=>w>D||w< -D))return null;
 let rem=goal.slice(), at=BigInt(b), bank=[], pre=0;const bits=new Uint8Array(b);
 function put(j,e){bank.push([j,e]);for(let k=0;k<=4;k++)rem[k]-=BigInt(e)*ch(j,k)}
 let acc=0n, flr=0, run=0;
 for(let j=0;j<b;j++) if(!os.has(j)){
   acc+=D+W[Math.floor(j/(b/8))];if(acc>=2n*D){acc-=2n*D;flr++;}
   seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;
   let n=acc?flr+(seed&1):flr;n=Math.max(run,Math.min(run+1,n));
   if(n>run){bits[j]=1;put(BigInt(j),1);}run=n;
 }
 pre=bank.length;
 if(rem[0])throw Error("rank");
 const initial=rem.map(String);
 function align(x,m){return (x+m-1n)/m*m;}
 let end=[], occ=new Set();let bm=[0,1].map(sign=>BigInt('0b'+Array.from(bits,(v,j)=>v===sign&&!os.has(j)?'1':'0').reverse().join('')));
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
   while((q<0n?-q:q)>= C*2n**K){
 let r=q<0n?-q:q,m=2n,n=4n;while(C*n**K<=r){m=n;n*=2n;}while(n-m>1n){let v=(m+n)/2n;if(C*v**K<=r)m=v;else n=v;}
 const sg=q<0n?-1:1;let found=false;
 for(let s=Math.min(Number(m),Math.floor((b-1)/(H.length-1)));s>=2&&!found;s--){
  let poss=bm[+(sg*H[0][1]<0)];
  for(let d=H.length-1;d>0&&poss;d--)poss&=bm[+(sg*H[d][1]<0)]>>BigInt(d*s);
  if(poss){let j=(poss&-poss).toString(2).length-1;
   for(let d=0;d<H.length;d++){let v=j+d*s;bm[bits[v]]&=~(1n<<BigInt(v));bits[v]^=1;put(BigInt(v),sg*H[d][1]);}
   q-=BigInt(sg)*C*BigInt(s)**K;found=true;
  }
 }
 if(!found)break;
}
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
 if(rem.some(Boolean))throw Error("not a witness");
 const raw=bank.length;
 const signs=new Map();for(const [j,e] of bank)signs.set(j,(signs.get(j)??0)+e);bank=[...signs.entries()].filter(([j,e])=>e);if(bank.some(([j,e])=>Math.abs(e)!==1))throw Error("duplicate result");
 
 let blockSign=new Map();
 for(const [j,e] of bank){
  if(j<BigInt(b)){if(e!==1||os.has(Number(j)))throw Error("prefix legality");continue;}
  const block=j/32n, sign=(pop(Number(j%32n))%2?-1:1)*e;
  if(blockSign.has(block)&&blockSign.get(block)!==sign)throw Error("orientation");
  blockSign.set(block,sign);
 }
 const holes=[0,x,z,x+z].map(v=>Number(2n*h)+v), lone=holes.map(i=>i^1);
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
 return {x,z,m,pre,rep:bank.filter(([j])=>j>=BigInt(b)).length,raw,at:String(at),width:"2^"+String(d+3n),initial,end};
}

const b0=126976, h0=Math.round(b0*48384/131072);
const out=witness(0,32n,b0,h0,null,true,37035);
if(out.width!=="2^20" || out.at!=="129376" || out.rep!==486 ||
 out.initial.join()!=="0,17965,809828535,17603474496889,234540516532295656")
 throw Error("certificate mismatch");
console.log(out);
```
