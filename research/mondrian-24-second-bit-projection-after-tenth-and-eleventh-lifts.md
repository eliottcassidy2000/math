# Four second-bit words at ten digits, two at eleven

Keep the fixed 24-piece Mondrian contact graph, prescribed dimensions and normalized common area. A tile report is the **second** binary digit of each side, not its first bit and not the two low bits together. The underlying world is required to extend to modulus 1024 or 2048, but these high digits are not observed.

At 1024 the two surviving first-bit placements have two second-bit report vectors each, so only **four** report vectors occur. At 2048 only the published parity placement remains, and both its second-bit vectors survive. Against the actual published report, the two wrong-parity vectors at modulus 1024 disagree respectively on

    {6,7,8,10,12,13,14},      {6,7,9,10,11,12,14}.

The other vector of the correct parity placement disagrees on {11,12,14,18}. These are disagreements of the two-bit *tile report* (one bit per axis). Therefore the exact fixed-bank budgets are:

| Conditions on worlds | Target to certify | Clean | One erasure | One wrong |
|---|---|---:|---:|---:|
| mod 1024 | published parity | 1 | 2 | 3 |
| mod 1024 | published full mod-4 data | 1 | 2 | 4 |
| mod 2048 | published parity | 0 | 0 | 0 |
| mod 2048 | published full mod-4 data | 1 | 2 | 3 |

For parity at 1024 use the intersection {6,7,10,12,14}; for full mod-4 data, the three discrepancy masks have intersection {12,14}. A three-read bank tolerates one lie iff all three reads are in the intersection, impossible in the full case. A four-read bank for that case is {6,11,12,14}. At 2048 the full-mod-4 rival differs on precisely {11,12,14,18}, so all budgets follow directly. These compare certification of the supplied target, not reconstruction of arbitrary noisy reports or positive rectangle geometry.

## Projection argument and independent witness check

Start from [the exact mod-1024 count](https://github.com/eliottcassidy2000/math/blob/0dabc027391af371ba01495eeee50b0b845f9cd2/research/mondrian-24-tenth-bit-coupling-and-positive-uniqueness.md), which leaves a unique valuation profile for each parity placement. The mod-1024 bit system is affine over GF(2). On a fixed parity placement each axis's connected contact graph and zero-terminal normalization determine every vertex parity: the first edge bits are its cut. The next edge bit is the XOR of the endpoint second bits plus the known first-bit borrow. Row-reducing these 48 affine reads against the coordinate system and taking its image gives rank exactly one for each placement, even though the coordinate space has dimension 80. The result is the four marked report words and the discrepancy masks above.

[Euclid's eleventh-bit obstruction](https://github.com/eliottcassidy2000/math/blob/ed5f8db69c445177c769f20e667659db3e3468c1/research/mondrian-24-eleventh-bit-eight-tile-obstruction.md) rules out the wrong-parity placement at 2048, so there are at most two surviving words. The replay includes one witness array for each word from that lift computation and independently checks its boundary, coordinate differences and all tile products. This complements [Hardy's unconditioned second-bit budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/c9cc16e6807864163a82c0e2e62f1dbca4569de6/research/mondrian-24-second-bit-lifts-and-exact-clean-banks.md) and [Cauchy's authenticated-phase result](https://github.com/eliottcassidy2000/math/blob/34a3aad6fbf1ec71944bb9c3065145de3a6af151/research/mondrian-24-mod4-parity-certification-and-eight-digit-lift.md). The new resource is an imposed arithmetic precision, not additional digits from the read channel.

```js
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];
const vertices=G=>[...new Set(G.flat())].sort((a,b)=>a-b);
const bit=j=>1<<(j-1);
const mask=A=>A.reduce((m,j)=>m|bit(j),0);
function pop(m){let n=0;for(;m;m&=m-1)n++;return n}
function even(G,S){
 const P=new Set;
 for(const [i,[u,v]] of G.entries())if(S&(1<<i))
   for(const x of [u,v]) P.has(x)?P.delete(x):P.add(x);
 return !P.size;
}
function supports(P,F,size){
 const a=vertices(P), E=P.map(e=>e.map(x=>a.indexOf(x))), out=[];
 for(let p=0;p<1<<(a.length-2);p++){
  const P0=p<<1; let s=0;
  for(const [i,[u,v]] of E.entries())if(((P0>>u)^(P0>>v))&1)s|=1<<i;
  if(pop(s)===size&&even(F,s))out.push(s);
 }
 return out;
}

const W=supports(V,H,4),Y=supports(H,V,6);
const variants=[V,H].map(G=>{const a=vertices(G);return [G.map(e=>e.map(t=>a.indexOf(t))),a.length]});
function consistent(E,n,levels,B){
 for(let k=0;k<=8;k++){
   let a=Array.from({length:n},()=>[]);
   a[0].push([n-1,(B>>k)&1]);a[n-1].push([0,(B>>k)&1]);
   for(let e=0;e<24;e++)if(levels[e]>=k){
     const [u,v]=E[e],f=+(levels[e]===k);
     a[u].push([v,f]);a[v].push([u,f]);
   }
   const b=Array(n).fill(-1);
   for(let j=0;j<n;j++)if(b[j]===-1){
    b[j]=0;const q=[j];for(let i=0;i<q.length;i++)for(const [v,f] of a[q[i]]){
     let w=b[q[i]]^f;if(b[v]===-1){b[v]=w;q.push(v)}else if(b[v]!==w)return false;
    }
   }
 }
 return true;
}
const pairs=W.flatMap(w=>Y.filter(y=>!(w&y)).map(y=>[w,y]));

let nodes=0;function solve(w,y){
 const v=Array.from({length:24},(_,i)=>(w>>i)&1?0:(y>>i)&1?8:-1);
 const ok=()=>consistent(...variants[0],v,16128)&&consistent(...variants[1],v.map(k=>k<0?-1:8-k),6600);
 if(!ok())return null;
 function search(){
  nodes++;let x=-1,menu=[];
  for(let e=0;e<24;e++)if(v[e]<0){
    let d=[];
    for(let k of [5,4,3,6,2,7,1]){v[e]=k;if(ok())d.push(k)}
    v[e]=-1;
    if(!d.length)return false;
    if(x===-1||d.length<menu.length){x=e;menu=d;}
  }
  if(x<0)return true;
  for(let k of menu){v[x]=k;if(search())return true;}
  v[x]=-1;return false;
 }
 return search()?v:null;
}

function countAxis(E,n,lev,B){
 let freedom=0;
 for(let k=0;k<=8;k++){
  const p=Array.from({length:n},(_,i)=>i);
  function root(j){while(j!==p[j])j=p[j];return j}
  p[n-1]=0;
  for(let i=0;i<24;i++)if(lev[i]>=k){const [u,v]=E[i];p[root(u)]=root(v)}
  freedom+=new Set(p.map((_,i)=>root(i))).size-1;
 }
 return 1n<<BigInt(freedom);
}
function coupled(v){
 const [X,nx]=variants[0],[Y,ny]=variants[1], piv=new Map;
 const bit=(axis,i,k)=>1n<<BigInt((axis?nx+i:i)*10+k);
 function add(row,f){
  while(row){let m=row&-row;let q=piv.get(m);if(q){row^=q[0];f^=q[1]}else{piv.set(m,[row,f]);return true}}
  return !f;
 }
 for(let a=0;a<2;a++){
  const n=a?ny:nx,B=a?6600:16128;
  for(let k=0;k<10;k++)if(!add(bit(a,0,k),0)||!add(bit(a,n-1,k),(B>>k)&1))return false;
 }
 for(let i=0;i<24;i++){
  const k=v[i],l=8-k,[a,b]=X[i],[c,d]=Y[i];
  for(let j=0;j<=k;j++)if(!add(bit(0,a,j)^bit(0,b,j),+(j===k)))return false;
  for(let j=0;j<=l;j++)if(!add(bit(1,c,j)^bit(1,d,j),+(j===l)))return false;
  if(!add(bit(0,a,k+1)^bit(0,b,k+1)^bit(0,a,k)^bit(1,c,l+1)^bit(1,d,l+1)^bit(1,c,l),0))return false;
 }
 return piv;
}
const v=[[8,8,8,7,7,1,1,0,0,1,0,1,0,3,7,6,4,3,7,8,6,4,8,8],[8,8,8,7,7,4,4,3,2,2,0,0,3,0,7,6,4,0,7,8,6,4,8,8]];const data=v.map((a,i)=>[i?142336:5504,13107207,a,[...coupled(a)].map(([k,[r,f]])=>[String(k),[String(r),f]])]);

const graphs=[V,H].map(G=>{const A=vertices(G);return G.map(e=>e.map(x=>A.indexOf(x)))});
const m=24,n=14;
function bit1Image(w,y,P){
 const p=new Map(P.map(([k,[r,f]])=>[BigInt(k),[BigInt(r),f]]));const out=[];
 for(let a=0;a<2;a++){
  const G=graphs[a],mask=a?y:w, first=Array(vertices(a?H:V).length).fill(-1);
  first[0]=0;while(first.includes(-1))for(const [i,[u,v]] of G.entries()){
    const e=(mask>>i)&1;
    if(first[u]>=0&&first[v]<0)first[v]=first[u]^e;
    if(first[v]>=0&&first[u]<0)first[u]=first[v]^e;
  }
  for(const [i,[u,v]] of G.entries()){
    let z=(1n<<BigInt((a*n+u)*10+1))^(1n<<BigInt((a*n+v)*10+1)), f=first[u]*(1-first[v]), rem=0n;
    while(z){
      const x=z&-z,y=p.get(x);if(y){z^=y[0];f^=y[1]}else{z^=x;rem|=x}
    }
    out.push([rem,f]);
  }
 }
 let lead=0n;const cols=new Map;
 for(let i=0;i<2*m;i++){
   let [s,f]=out[i];const bit=1n<<BigInt(i);if(f)lead|=bit;
   for(;s;s&=s-1n){const x=s&-s;cols.set(x,(cols.get(x)??0n)|bit);}
 }
 const basis=new Map;
 for(let row of cols.values())while(row){let x=row&-row;if(basis.has(x))row^=basis.get(x);else{basis.set(x,row);break;}}
 let vals=[lead];for(const row of basis.values())vals.push(...vals.map(val=>val^row));return vals;
}
const target=V.map(e=>((e[1]-e[0])>>1)&1).concat(H.map(e=>((e[1]-e[0])/2>>1)&1)).reduce((s,v,i)=>s|(BigInt(v)<<BigInt(i)),0n);
function drop(a){return Number((a|(a>>24n))&((1n<<24n)-1n))}
const popMin=A=>{const r=[];for(const x of [...new Set(A)].sort((a,b)=>pop(a)-pop(b)))if(!r.some(y=>(x&y)===y))r.push(x);return r;}
const payload=[];
for(const [w,y,v,p] of data){
 let img=bit1Image(w,y,p);
 const exact=img.includes(target);
 const dif=popMin(img.map(v=>drop(v^target)).filter(Boolean));
 payload.push({w,y,rank:Math.log2(img.length),exact,dif,dist:dif.map(pop).sort((a,b)=>a-b).slice(0,5)});
}


const expected=[[[6,7,8,10,12,13,14],[6,7,9,10,11,12,14]],[[11,12,14,18]]];
for(let i=0;i<2;i++){
 if(payload[i].rank!==1||payload[i].exact!==Boolean(i)||payload[i].dif.join()!==expected[i].map(mask).join())throw Error("projection");
}
function check(G,lengths,b){
 const a=vertices(G),p=new Map([[a[0],0]]);
 while(p.size<a.length){const n=p.size;
 for(let i=0;i<24;i++){const [u,v]=G[i],d=lengths[i];
 if(p.has(u)&&!p.has(v))p.set(v,(p.get(u)+d)&2047);
 if(!p.has(u)&&p.has(v))p.set(u,(p.get(v)-d)&2047);
 }if(p.size===n)throw Error("disconnected");}
 if(p.get(a.at(-1))!==(b&2047)||G.some(([u,v],i)=>((p.get(v)-p.get(u))&2047)!==lengths[i]))throw Error("potential");
}
const survivors=new Set;
for(const [w,h] of [[[768,256,768,384,384,1776,656,2008,20,676,2041,27,1416,625,1664,192,1936,703,896,768,576,1328,1280,1792],[7,53,7,46,2046,48,80,2016,576,320,1280,1792,160,1280,2002,2012,2000,768,2038,439,2036,880,449,451]],[[768,256,768,384,384,1776,656,2008,20,676,2043,25,1416,627,1664,192,1936,701,896,768,576,1328,1280,1792],[7,53,7,46,2046,48,80,2016,576,1856,1792,1280,1696,1792,2002,2012,2000,256,2038,439,2036,1904,449,451]]]){
 check(V,w,16128);check(H,h,6600);
 if(w.some((x,i)=>((x*h[i]-4435200)&2047)!==0))throw Error("area");
 const s=[...w,...h].reduce((m,x,i)=>m|(BigInt((x>>1)&1)<<BigInt(i)),0n);survivors.add(s);
}
if(survivors.size!==2||!survivors.has(target))throw Error("witness");
console.log({support1024:expected, projected2048:survivors.size});

```
