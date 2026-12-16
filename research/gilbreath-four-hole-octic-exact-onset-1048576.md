# Exact four-hole octic onset: 1,048,576

Both surviving four-hole shapes, **(16,320)** and **(32,192)**, admit distinct physical flip subsets at dyadic width **2²⁰**, with holes starting at a=96,768. Together with the [all-shape exclusion through 2^19](https://github.com/eliottcassidy2000/math/blob/59703d957a28203732989fb577aef04689d2fb58/research/gilbreath-all-four-hole-octic-exclusion-524288.md), this gives the exact onset in the minimum-sign frozen four-hole sector. It supersedes the [2²¹ upper bound](https://github.com/eliottcassidy2000/math/blob/15a556869c3ce74709621c86a16e3112301bdd51/research/gilbreath-octic-two-shapes-width-2097152-rounded-prefix-sparse-repair.md). The signs are frozen virtual probe signs, not consecutive-prime gap data.

| Gaps | Lone plus-bit mask | Distinct slots finally flipped | Repair toggles after rounding |
|---|---:|---:|---:|
| (16,320) | 10 | 45,070 | 1,268 |
| (32,192) | 5 | 40,926 | 1,570 |

## Reserve the switches before fitting the fractional chart

Start with the [exact joint Newton targets and eight fractional slabs](https://github.com/eliottcassidy2000/math/blob/23d5cf61bc5d5b43b56812d9a3f5aa23251ada6f/research/gilbreath-octic-million-width-signed-quartic-capacity.md). A grade-k switch is a signed set of distinct slots whose lower binomial moments vanish. Its positive slots are initialized unselected, and its negative slots selected. Activating the switch adds the positive slots and removes the negative ones, so the net count is zero. Unlike the earlier suffix method, there is **no** requirement that the sign pattern match a neutral 32-slot block: these are true replacements inside the same board.

Reserve copies of both signs for each balanced digit of each grade k=1,2,3,4. A digit at level d pays 2^(kd). At small d use [Fermat's compact primitive kernels](https://github.com/eliottcassidy2000/math/blob/6f2df5f46b44fb8bdd07ef34c2182ca466fbfb64/research/fermat-gilbreath-octic-primitive-local-gadgets-and-explicit-width.md). At larger d use products of W^(s a_i)−1 with step lists (1), (1,4), (1,2,4), (1,2,4,32), respectively. Their products are powers of 2^k, so an appropriate dyadic dilation pays the exact digit. The subset sums are distinct, and translation preserves the leading grade and all lower zeros. Greedily place each copy in free physical slots, largest grades and digits first. For each shape the four blocked pair slots and all switch slots together reserve 5,784 positions out of 131,072.

Now refit the five free slab densities **after** removing the reserved slots and subtracting the already selected negative slots. This order is the key: inserting switches after rounding would conflict with occupancy, and solving the fractional bank before reserving them leaves the wrong target. The remaining fractional weights still lie strictly between zero and one, certified exactly. Round those free slots by carrying the cumulative fractional mass with initial offset 1/2. The total number of flips is exact. The grade-1 through grade-4 residuals fit the reserved balanced digit banks. Activate them in increasing grade, without reusing a slot.

The replay first certifies all five integral Newton sums. It then recomputes the degree-0 to degree-6 coefficients of the original probe after dividing out (1−X)^2 from the two stencils. Both vectors vanish, certifying the octic directly. Neither proof replaces prime gaps by virtual data without saying so.

## Exact replay (JavaScript)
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
function close(which, phase=32n, caps=[14,14,13,13], seed=0) {
 const [x,z,piv,fix,w]=cases[which], h=48384n;
 const [m,...C0]=test(x,z,0)[0];
 const off=[0,x,z,x+z].map(i=>Number(h)+(i>>1)), hole=new Set(off);
 const goal=Array.from({length:5},(_,k)=>choose(b,k+1)/2n+C0.slice(0,k+1).reduce((s,e,j)=>s+BigInt(e)*choose(h,k-j),0n));
 const reserved=new Set(off), init=new Set(), gadget={}, O=[null,[1],[1,4],[1,2,4],[1,2,4,32]], extra=[0,0,1,1,2];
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
 return {x,z,m,phase:String(phase),seed,caps,reserved:reserved.size,pre,used,repairs,flips:selected.size};
}
const result=[close(0),close(1)];
if(result[0].flips!==45070||result[1].flips!==40926||result[0].repairs!==1268||result[1].repairs!==1570)
 throw Error("unexpected witness");
console.log(result);
```
