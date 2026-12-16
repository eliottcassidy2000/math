# An independent eight-slab witness at the exact four-hole degree-nine onset

There is a distinct-flip witness through degree nine at dyadic width **2²² = 4,194,304**. With [Shannon's all-shape exclusion through 2²¹](https://github.com/eliottcassidy2000/math/blob/dce9bb8955530cccd201136aa52beed825560d73/research/gilbreath-four-hole-degree-nine-excluded-through-2097152.md), this gives the exact onset in the same minimum-sign frozen four-hole model. It uses the adjacent-hole shape **(x,z)=(1,16384)** that passed the sixth Newton lattice screen but could not physically fit at the preceding width. It does not realize a consecutive-prime tape.

In parallel, [Hadamard verified a sixteen-slab witness](https://github.com/eliottcassidy2000/math/blob/be348a57eb43b5e26ac2ff9fc7783aa925ab4f72/research/gilbreath-four-hole-nonic-exact-onset-4194304.md) at a different placement. The following is the independent eight-slab fit, with a different flip set and placement.

The first missing block is a=516096, so the four holes are 516096, 516097, 532480, 532481. Both touched pair slots are fully missing. The flip set has **196,607 distinct slots**, none of them missing, on a board of b=524288 pair slots. There are **8,264** individual grade-repair toggles, after counting only the switches actually activated. The replay checks the original composed probe directly, not just the Newton moment targets.

## The new repair: a grade-five unit from two lagged grade-four units

Extend [Shannon's reserved-switch octic construction](https://github.com/eliottcassidy2000/math/blob/f8736bc27803322ec083e7a79225940966aab380/research/gilbreath-four-hole-octic-exact-onset-1048576.md) from five moments to six; compare [Gauss's general interior saturation theorem](https://github.com/eliottcassidy2000/math/blob/99f2a300886d17db1ae9ab1718197cdca803438f/research/contracted-newton-zonotope-exact-distinct-subset-saturation.md). Here an explicit finite choice matters: asymptotic saturation alone does not give this width.

Let P₄(W) denote the signed grade-four unit, supported at distinct exponents in [0,95]. Normalize its grade-four coefficient in W−1 to +1. Its two translated differences at lags 97 and 96 have grade-five coefficients 97 and 96. Put the first in [0,192] and subtract the second shifted by 200, to form
```
P₅(W) = (W^97−1)P₄(W) − W^200(W^96−1)P₄(W).
```
The ranges and the translates within each range are disjoint. This is a signed unit of grade five with 1 in that coordinate and zero in all lower coordinates; no large Bézout multiplicity is needed. At dyadic scale d≥2 use the ordinary five-factor Thue–Morse switch at stride 2^(d−2); its grade-five coefficient is 2^10·2^(5(d−2))=2^(5d). This permits a balanced base-32 repair on the highest grade using the unit only for the two smallest scales.

## The finite fit

The even-start correction jet before translation is
```
(-65537, -268439552, -732890309376,
 -1500512754074880, -2457408505779636507, -3353364308693544833226).
```
Translate it by h=258048 pair slots and add half of the complete-board Newton jet. Reserve the positive and negative signed digit switches before fitting, as in the octic proof. Use eight slabs of 65536 slots, fixing weights 12/16 and 3/16 in slabs 1 and 5 (zero-based). Solve the remaining six weights against all six exact power moments of the free slots; they all lie strictly between zero and one. Round cumulatively and activate the disjoint radix switches grade by grade. The replay computes the six weights and checks those inequalities with integers. It further checks distinct slots, removal/addition legality, grade-five normalization, absence of flips at holes, all residual moments, and the independent Taylor expansion after removing the fixed double zero through grade seven.

```js
function choose(n,k){n=BigInt(n);let r=1n;for(let j=1n;j<=k;j++)r=r*(n-j+1n)/j;return r}
const U=Array.from({length:6},(_,j)=>{let f=[1n,0n,0n,0n,0n,0n];for(let q=0;q<j;q++){f=f.map((_,k)=>f.slice(0,k).reduce((s,c,l)=>s+c*choose(8,k-l),0n))}return f})
function test(x,z,e){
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
const b=524288;
const pow=([n,s,q,u,v,w])=>[n,s,2n*q+s,6n*u+6n*q+s,24n*v+36n*u+14n*q+s,120n*w+240n*v+150n*u+30n*q+s];
function sumPowers(n){
 const s=n*(n-1n)/2n;
 return [n,s,n*(n-1n)*(2n*n-1n)/6n,s*s,
  (n-1n)*n*(2n*n-1n)*(3n*n*n-3n*n-1n)/30n, (n-1n)**2n*n*n*(2n*n*n-2n*n-1n)/12n];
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
const diff=(g,l)=>g.flatMap(([j,e])=>[[j,-e],[j+l,e]]);
G.push([...diff(G[4],97n),...diff(G[4],96n).map(([j,e])=>[j+200n,-e])]);
for(let i=0;i<=5;i++){
 const jet=Array.from({length:6},(_,k)=>G[i].reduce((s,[j,e])=>s+BigInt(e)*ch(j,k),0n));if(jet[i]===-1n)G[i]=G[i].map(([j,e])=>[j,-e]);else if(jet[i]!==1n)throw Error(String(jet));if(jet.slice(0,i).some(Boolean))throw Error("jet");
}


function close(x=1,z=16384,h0=258048,e=0,mask=0,piv=[0,1,2,5,6,7],w=[0n,0n],phase=32n,caps=[17,17,16,15,16],seed=0) {
 const h=BigInt(h0),fix=[0,1,2,3,4,5,6,7].filter(i=>!piv.includes(i));
 const [m,...C0]=test(x,z,e).find(a=>a[0]===mask)??[];
 if(m===undefined)return {bad:"jet"};
 const off=[...new Set([0,x,z,x+z].map(i=>Number(h)+((i+e)>>1)))], hole=new Set(off);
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
 let C=Array.from({length:8},(_,i)=>{const l=BigInt(i)*65536n,r=l+65536n,f=sumPowers(l);return sumPowers(r).map((v,k)=>v-f[k]);});
 let Y=pow(goal);
 for(let j of reserved){const J=BigInt(j);for(let k=0;k<=5;k++){const v=J**BigInt(k);C[j>>16][k]-=v;if(init.has(j))Y[k]-=v;}}
 const M=Y.map((_,k)=>piv.map(i=>C[i][k]));
 const y=Y.map((a,k)=>16n*a-fix.reduce((s,i,j)=>s+(8n+w[j])*C[i][k],0n));
 const v=det(M),sgn=v<0n?-1n:1n, D=16n*v*sgn;
 let W=Array(8);fix.forEach((s,i)=>W[s]=(8n+w[i])*v*sgn);
 piv.forEach((s,j)=>W[s]=sgn*det(M.map((r,i)=>r.map((v,k)=>j===k?y[i]:v))));
 if(!D||W.some(w=>w<=0n||w>=D))return {bad:"fractional"};
 let acc=D*phase/64n, selected=new Set(init), rem=goal.slice();
 function put(j,e){if(e===1){if(selected.has(j))throw Error("repeat +");selected.add(j)}else{if(!selected.delete(j))throw Error("repeat -");}
  for(let k=0;k<=5;k++)rem[k]-=BigInt(e)*ch(j,k)}
 for(let j of init)for(let k=0;k<=5;k++)rem[k]-=ch(j,k);
 for(let j=0;j<b;j++)if(!reserved.has(j)){
   acc+=W[j>>16];if(acc>=D){acc-=D;put(j,1);}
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
 const H0=[0,x,z,x+z].map(j=>j+2*h0+e),L0=H0.map(j=>j^1).filter(j=>!H0.includes(j));
 let R=Array(6).fill(0n);
 for(let j=0;j<b;j++)if(!hole.has(j))for(let k=0;k<6;k++)R[k]+=(selected.has(j)?-1n:1n)*ch(8*j,k);
 const H=k=>k<0?0n:H0.reduce((s,j,i)=>s+BigInt([1,-1,-1,1][i])*ch(4*j,k),0n);
 const L=k=>k<0?0n:L0.reduce((s,j,i)=>s+BigInt((m>>i&1)*2-1)*ch(4*j,k),0n);
 for(let k=0;k<=7;k++){
  let v=2n*H(k)+H(k-1)-L(k-1);
  for(let r=1;r<=4&&r<k;r++)v-=ch(4,r)*R[k-r-1];
  if(v)throw Error('direct mismatch');
 }
 return {x,z,m,phase:String(phase),seed,caps,reserved:reserved.size,pre,used,repairs,flips:selected.size};
}

const result=close(1,16384,258048,0,0,[0,2,3,4,6,7],[4n,-5n]);
if(result.flips!==196607 || result.repairs!==8264 || result.reserved!==33682)
 throw Error("nonic witness not reproduced");
console.log(result);
```

**Archive transfers.** [Berggren twist shell projectors](https://github.com/eliottcassidy2000/math/blob/364a232d10585b5cead3b6616528958cebad8e21/research/gauss-berggren-twist-shell-joint-independence.md) isolate one component before synchronizing the others; the radix repair isolates the first live Newton grade before any rounding correction. [Pell–Tate packing versus isogeny degree](https://github.com/eliottcassidy2000/math/blob/054c2009bc57d2ca529a6ec140cd7e3a915813dd/research/tate_pell_hexagonal_exact_minimum_isogeny.md) separates a geometric optimum from an integral map cost; here fractional feasibility is separated from actual distinct flips. [The nine-clock partner return](https://github.com/eliottcassidy2000/math/blob/f03d960be8f102ba4824e4b5216936c41bc34be7/research/paley-nine-mixed-excursion-exact-partner-return.md) preserves a named mark after the coarse sign is fair; here named switch slots are reserved before aggregate rounding, so passing moments cannot accidentally reuse a site.
