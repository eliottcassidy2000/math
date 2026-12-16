# The first frozen octic has at least 876 distinct shape/placement pairs

The [exact onset of 2²⁰](https://github.com/eliottcassidy2000/math/blob/f8736bc27803322ec083e7a79225940966aab380/research/gilbreath-four-hole-octic-exact-onset-1048576.md) initially supplied one translation for each shape. Fit the same Newton targets while reserving a neutral guard at *both* ends. Four guarded exact solutions then give entire translation families on that same board:

| Shape | First hole of base | Guard per side, pair slots | Distinct placements | Final flips |
|---|---:|---:|---:|---:|
| (16,320) | 96,768 | 3,712 | 233 | 45,070 |
| (16,320) | 97,921 | 3,840 | 241 | 45,070 |
| (32,192) | 97,536 | 3,072 | 193 | 40,926 |
| (32,192) | 97,793 | 3,328 | 209 | 40,926 |

Each progression includes both endpoints a−2g and a+2g, in steps of 64 in first-hole coordinates. Within a shape the two progressions are disjoint by parity. The count is a lower bound, not a census of all possible translations.

## Why the interior can slide without re-solving the moments

Use W=X⁸, as in the [neutral primitive gadget construction](https://github.com/eliottcassidy2000/math/blob/6f2df5f46b44fb8bdd07ef34c2182ca466fbfb64/research/fermat-gilbreath-octic-primitive-local-gadgets-and-explicit-width.md). A whole 32-pair block with Thue–Morse signs has polynomial, up to translation and sign,
```
∏_(i=0)^4 (1−W^(2^i)).
```
It vanishes through degree four in W−1, so it disappears from the five signed moment constraints. Give every guard block its Thue–Morse half as fixed flips *before* reserving the digit switches and solving the fractional slabs. No later switch touches a guard block.

Remove the guard, translate the whole interior (holes, lone partners, and pair signs) by any multiple δ of 32 with |δ|≤g, and fill the uncovered boundary with complete neutral blocks. The paired polynomial is multiplied by W^δ up to contributions vanishing through order four. The hole and lone-partner polynomials pick up the same multiplier, because the first-hole coordinate changes by 2δ. Thus the exact octic identity still holds and all addressed sites remain distinct. This is finite translation in a bounded board, not a claim of wraparound invariance.

The remaining boundary contains exactly 2g/32 neutral blocks, regardless of δ. Their whole-word signs are independent: reversing any block preserves every ledger and its 16 flips while changing the selected set. Consequently **each of the 876 certified shape/placement pairs has at least 2¹⁹² different subsets** at onset. No multiplicity claim is made for consecutive primes; these are frozen virtual probes.

## Exact replay

This is the reserved-switch replay with two changes: the holes take a supplied start and parity, and the fixed guard flips are inserted before fitting the residual. It checks the guard bit-by-bit, verifies all five integer moments, and recomputes the original probe coefficients.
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
function close(which, phase=32n, caps=[14,14,13,13], seed=0, hh=48384, parity=0, direct=true, g=0) {
 const [x,z,piv,fix,w]=cases[which], h=BigInt(hh);
 const [m,...C0]=test(x,z,parity)[0];
 const off=[0,x,z,x+z].map(i=>Number(h)+(i>>1)), hole=new Set(off);
 const goal=Array.from({length:5},(_,k)=>choose(b,k+1)/2n+C0.slice(0,k+1).reduce((s,e,j)=>s+BigInt(e)*choose(h,k-j),0n));
 const reserved=new Set(off), init=new Set(), gadget={}, O=[null,[1],[1,4],[1,2,4],[1,2,4,32]], extra=[0,0,1,1,2];
 for(let j=0;j<b;j++){if(j<g||j>=b-g){reserved.add(j);if(pop(j%32)&1)init.add(j);}}
 function ker(d){let points=[[0,1]];for(let x of d)points=points.flatMap(([j,e])=>[[j,-e],[j+x,e]]);return points}
 for(let k=4;k>=1;k--)for(let d=caps[k-1];d>=0;d--){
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
 let C=Array.from({length:8},(_,i)=>{const l=BigInt(i)*16384n,r=l+16384n,f=sumPowers(l);return sumPowers(r).map((v,k)=>v-f[k]);});
 let Y=pow(goal);
 for(let j of reserved){const J=BigInt(j);for(let k=0;k<=4;k++){const v=J**BigInt(k);C[j>>14][k]-=v;if(init.has(j))Y[k]-=v;}}
 const M=Y.map((_,k)=>piv.map(i=>C[i][k]));
 const y=Y.map((a,k)=>16n*a-fix.reduce((s,i,j)=>s+(8n+w[j])*C[i][k],0n));
 const v=det(M),sgn=v<0n?-1n:1n, D=16n*v*sgn;
 let W=Array(8);fix.forEach((s,i)=>W[s]=(8n+w[i])*v*sgn);
 piv.forEach((s,j)=>W[s]=sgn*det(M.map((r,i)=>r.map((v,k)=>j===k?y[i]:v))));
 if(!D||W.some(w=>w<=0n||w>=D))return {bad:"fractional"};
 let acc=D*phase/64n, selected=new Set(init), rem=goal.slice();
 function put(j,e){if(e===1){if(selected.has(j))throw Error("repeat +");selected.add(j)}else{if(!selected.delete(j))throw Error("repeat -");}
  for(let k=0;k<=4;k++)rem[k]-=BigInt(e)*ch(j,k)}
 for(let j of init)for(let k=0;k<=4;k++)rem[k]-=ch(j,k);
 for(let j=0;j<b;j++)if(!reserved.has(j)){
   acc+=W[j>>14];if(acc>=D){acc-=D;put(j,1);}
 }
 let pre=rem.map(String), repairs=0,used=[];
 if(rem[0])throw Error('rank');
 for(let k=1;k<=4;k++){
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
 const H0=[0,x,z,x+z].map(j=>j+2*hh+parity),L0=H0.map(j=>j^1);
 if(direct){for(let jj=0;jj<b;jj++){if ((jj<g||jj>=b-g)&&selected.has(jj)!==Boolean(pop(jj%32)&1))throw Error('guard overwritten');}
let R=Array(5).fill(0n);
 for(let j=0;j<b;j++)if(!hole.has(j))for(let k=0;k<5;k++)R[k]+=(selected.has(j)?-1n:1n)*ch(8*j,k);
 const H=k=>k<0?0n:H0.reduce((s,j,i)=>s+BigInt([1,-1,-1,1][i])*ch(4*j,k),0n);
 const L=k=>k<0?0n:L0.reduce((s,j,i)=>s+BigInt((m>>i&1)*2-1)*ch(4*j,k),0n);
 for(let k=0;k<=6;k++){
  let v=2n*H(k)+H(k-1)-L(k-1);
  for(let r=1;r<=4&&r<k;r++)v-=ch(4,r)*R[k-r-1];
  if(v)throw Error('direct mismatch');
 }
 } return {x,z,m,hh,parity,g,phase:String(phase),seed,caps,reserved:reserved.size,pre,used,repairs,flips:selected.size};
}
const cases2=[[0,48384,0,3712,1298],[0,48960,1,3840,1598],
              [1,48768,0,3072,1226],[1,48896,1,3328,1296]];
let total=0;
for(const [w,h,e,g,rep] of cases2){
 const q=close(w,32n,[14,14,13,13],0,h,e,true,g);
 if(q?.flips!==[45070,40926][w]||q.repairs!==rep)throw Error("bad guard witness");
 total+=2*g/32+1;
 console.log([w,2*h+e,g,q.flips,q.repairs,2*g/32+1]);
}
if(total!==876)throw Error("translation count");

```
