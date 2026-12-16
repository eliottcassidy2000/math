# 68 exact translated four-hole octics at the sharp dyadic width

At width 2²⁰, the [first exact constructions](https://github.com/eliottcassidy2000/math/blob/f8736bc27803322ec083e7a79225940966aab380/research/gilbreath-four-hole-octic-exact-onset-1048576.md) place the first hole at 96,768. The onset is not tied to that placement. The following 68 distinct shape/placement witnesses each match the five Newton moments exactly, and the replay verifies the original probe through degree eight. They are frozen-probe witnesses, not consecutive-prime tapes.

Write the first hole as a=2h+e. Each h in the table works at **both** e=0 and e=1.

| Shape | h values (inclusive, step 2,048) | Exact witnesses |
|---|---|---:|
| (16,320) | 40960 through 92160 | 52 |
| (32,192) | 47,104 through 53,248; 77,824 through 83,968 | 16 |

In particular the (16,320) shape still works at the centered grid point h=65,536, for both parities. A grid point missing from the table is **not** excluded; this is a list of exact certificates, not a classification of every placement.

Compared with [Heraclitus's 876 neutral-guard translates](https://github.com/eliottcassidy2000/math/blob/22491a9d92ecd160506bac496642d3d061603873/research/gilbreath-octic-onset-neutral-guards-876-exact-translates.md), only 13 entries of this grid overlap: 7 for (16,320), and 6 for (32,192). The union therefore certifies **931 distinct frozen shape/placement pairs**. Adding [the independent 16-slot cyclic guard families](https://github.com/eliottcassidy2000/math/blob/3e9a757f836441108c66f513256f48f7f2dfbe6b/research/gilbreath-octic-onset-translation-families-neutral-guards.md) gives 2,756 pairs before refitting. This grid adds **49** beyond that combined set, for **2,805** distinct placements from all three methods. The replay below verifies the overlaps.

## What changes with the translation

Keep the same distinct signed digit switches, but after the hole marks are moved, refit the free slab weights rather than reusing the three originally fixed weights. First (only to find candidate weights) minimize the maximum absolute centered slab weight in the eight-slab moment fit. There are five equations, eight signed weights, and one auxiliary envelope variable; a vertex has four additional saturated weight inequalities in this full-rank model. Enumerating the four active slabs and their signs gives candidate near-balanced fits. Round three of those density parameters to multiples of 10⁻⁸ and store them. The replay then ignores the floating-point search, solves the other five densities in exact arithmetic, and verifies every final integer moment and the direct polynomial probe. Thus near-boundary numerical fits cannot result in false certificates.

This extends the earlier switch preallocation, not the separate degree-nine bracket or arithmetic realization.

## Exact replay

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
function close(which, phase=32n, caps=[14,14,13,13], seed=0,h=48384n,verify=false,e=0,t=0,certificate=null) {
 const [x,z]=cases[which];
 const row=test(x,z,e)[t];if(!row)return null;const [m,...C0]=row;
 const off=[0,x,z,x+z].map(i=>Number(h)+(e+i>>1)), hole=new Set(off);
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
 const [fix,raw]=certificate, F=raw.map(BigInt), den=100000000n;
 const piv=[0,1,2,3,4,5,6,7].filter(i=>!fix.includes(i));
 const M=Y.map((_,k)=>piv.map(i=>C[i][k]));
 const y=Y.map((a,k)=>den*a-fix.reduce((s,i,j)=>s+F[j]*C[i][k],0n));
 const v=det(M),sgn=v<0n?-1n:1n, D=den*v*sgn;
 let W=Array(8);fix.forEach((s,i)=>W[s]=F[i]*v*sgn);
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
 if(verify){
 const H0=[0,x,z,x+z].map(j=>j+e+Number(2n*h)),L0=H0.map(j=>j^1);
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
 return {x,z,m,e,t,h:String(h),phase:String(phase),seed,fit:[fix,F.map(String)],caps,reserved:reserved.size,pre,used,repairs,flips:selected.size};
}

const fixtures = [[0,40960,0,10,[[1,2,3],["2555334","2555334","2555334"]],1490],[0,40960,1,10,[[1,2,3],["2556015","2556015","2556015"]],950],[0,43008,0,10,[[1,2,3],["5472566","5472566","5472566"]],1068],[0,43008,1,10,[[1,2,3],["5473309","5473309","5473309"]],1118],[0,45056,0,10,[[1,2,3],["8159947","8159947","8159947"]],1452],[0,45056,1,10,[[1,2,3],["8160471","8160471","8160471"]],1308],[0,47104,0,10,[[1,2,3],["10391738","10391738","10391738"]],1120],[0,47104,1,10,[[1,2,3],["10392303","10392303","10392303"]],974],[0,49152,0,10,[[2,3,4],["12224894","12224894","12224894"]],1478],[0,49152,1,10,[[2,3,4],["12224378","12224378","12224378"]],1332],[0,51200,0,10,[[2,3,4],["10306704","10306704","10306704"]],1492],[0,51200,1,10,[[2,3,4],["10306282","10306282","10306282"]],1360],[0,53248,0,10,[[2,3,4],["8784552","8784552","8784552"]],1580],[0,53248,1,10,[[2,3,4],["8784231","8784231","8784231"]],1730],[0,55296,0,10,[[2,3,4],["7681148","7681148","7681148"]],1356],[0,55296,1,10,[[2,3,4],["7680930","7680930","7680930"]],1056],[0,57344,0,10,[[2,3,4],["7014098","7014098","7014098"]],1460],[0,57344,1,10,[[2,3,4],["7013989","7013989","7013989"]],1304],[0,59392,0,10,[[2,3,4],["6795913","6795913","6795913"]],1494],[0,59392,1,10,[[2,3,4],["6795915","6795915","6795915"]],1592],[0,61440,0,10,[[2,3,4],["6894956","6894956","6894956"]],1090],[0,61440,1,10,[[2,3,4],["6894798","6894798","6894798"]],1522],[0,63488,0,10,[[2,3,4],["6411680","6411680","6411680"]],1482],[0,63488,1,10,[[2,3,4],["6411602","6411602","6411602"]],1388],[0,65536,0,10,[[2,3,4],["6259116","6259116","6259116"]],1232],[0,65536,1,10,[[2,3,4],["6259120","6259120","6259120"]],1502],[0,67584,0,10,[[2,3,4],["6438760","6438760","6438760"]],972],[0,67584,1,10,[[2,3,4],["6438844","6438844","6438844"]],1128],[0,69632,0,10,[[1,3,4],["93145695","6854305","6854305"]],1278],[0,69632,1,10,[[1,3,4],["93145801","6854199","6854199"]],1290],[0,71680,0,10,[[1,3,4],["93352092","6647908","6647908"]],1388],[0,71680,1,10,[[1,3,4],["93352086","6647914","6647914"]],1048],[0,73728,0,10,[[1,3,4],["93100668","6899332","6899332"]],1412],[0,73728,1,10,[[1,3,4],["93100551","6899449","6899449"]],1072],[0,75776,0,10,[[1,3,4],["92399219","7600781","7600781"]],1344],[0,75776,1,10,[[1,3,4],["92398994","7601006","7601006"]],904],[0,77824,0,10,[[1,3,4],["91260677","8739323","8739323"]],1220],[0,77824,1,10,[[1,3,4],["91260346","8739654","8739654"]],1324],[0,79872,0,10,[[1,3,4],["89703109","10296891","10296891"]],1388],[0,79872,1,10,[[1,3,4],["89702679","10297321","10297321"]],1336],[0,81920,0,10,[[1,3,4],["87749721","12250279","12250279"]],1070],[0,81920,1,10,[[1,3,4],["87749197","12250803","12250803"]],1074],[0,83968,0,10,[[3,4,5],["10589880","10589880","10589880"]],1104],[0,83968,1,10,[[3,4,5],["10589320","10589320","10589320"]],1256],[0,86016,0,10,[[3,4,5],["8376474","8376474","8376474"]],1402],[0,86016,1,10,[[3,4,5],["8375954","8375954","8375954"]],1396],[0,88064,0,10,[[2,4,5],["94335408","5664592","5664592"]],1136],[0,88064,1,10,[[2,4,5],["94336145","5663855","5663855"]],1330],[0,90112,0,10,[[2,4,5],["97224489","2775511","2775511"]],870],[0,90112,1,10,[[2,4,5],["97225163","2774837","2774837"]],1412],[0,92160,0,10,[[2,4,5],["99829994","170006","170006"]],1382],[0,92160,1,10,[[2,4,5],["99830592","169408","169408"]],1598],[1,47104,0,5,[[1,2,3],["2332994","2332994","2332994"]],1578],[1,47104,1,5,[[1,2,3],["2333670","2333670","2333670"]],1204],[1,49152,0,5,[[2,3,4],["4609978","4609978","4609978"]],828],[1,49152,1,5,[[2,3,4],["4609359","4609359","4609359"]],1142],[1,51200,0,5,[[2,3,4],["2297052","2297052","2297052"]],1318],[1,51200,1,5,[[2,3,4],["2296546","2296546","2296546"]],1018],[1,53248,0,5,[[2,3,4],["459949","459949","459949"]],1454],[1,53248,1,5,[[2,3,4],["459562","459562","459562"]],1586],[1,77824,0,5,[[1,3,4],["99638295","361705","361705"]],1214],[1,77824,1,5,[[1,3,4],["99637901","362099","362099"]],1710],[1,79872,0,5,[[1,3,4],["97772027","2227973","2227973"]],1582],[1,79872,1,5,[[1,3,4],["97771513","2228487","2228487"]],1614],[1,81920,0,5,[[1,3,4],["95429359","4570641","4570641"]],1164],[1,81920,1,5,[[1,3,4],["95428733","4571267","4571267"]],952],[1,83968,0,5,[[3,4,5],["2646904","2646904","2646904"]],1310],[1,83968,1,5,[[3,4,5],["2646233","2646233","2646233"]],1200]];
for (const [i,h,e,m,cert,n] of fixtures) {
 const w=close(i,32n,[14,14,13,13],0,BigInt(h),true,e,0,cert);
 if (!w || w.repairs!==n || w.m!==m || w.flips!==[45070,40926][i]) throw Error('fixture '+[i,h,e]);
}
const seen=new Set();
for(const [i,a,g] of [[0,96768,3712],[0,97921,3840],[1,97536,3072],[1,97793,3328]])
 for(let x=a-2*g;x<=a+2*g;x+=64)seen.add(i+':'+x);
if(seen.size!==876)throw Error('guard count');
for(const [i,h,e] of fixtures)seen.add(i+':'+(2*h+e));
if(seen.size!==931)throw Error('union count');
for(const [i,lo,hi] of [[0,76288,117248],[1,80384,113152]])
 for(let x=lo;x<=hi;x+=32)seen.add(i+':'+x);
if(seen.size!==2805)throw Error('three-way union count');
console.log('verified', fixtures.length, 'all families', seen.size);

```
