# One late Rule 30 rotation schedule has joint capacity three, not six

**Proved at cyclic width eight.** A single full-weight schedule can make late times \(17,25,48\) **jointly** uniform using left rotations \(0,6,0\), respectively. No four distinct late phases admit even **three-wise** uniformity under any one spatial rotation schedule, with any finite bank of independent same-row seeds and shared per-row weights. Thus the maximum for joint uniformity is exactly three, both on all 40 late phases and inside the unique rotation-compatible 24-phase family. This differs from [Kaczynski's six-time optimum for pairwise uniformity](kaczynski_rule30_nim_exact_one_rotation_schedule_capacity_20261211.md).

## Lower certificate

For each time, a row reads its Rule 30 output after the prescribed rotation and then multiplies by the row's fixed nonzero Nim weight. Independent rows convolve. A joint Walsh character vanishes precisely when at least one normalized single-row factor is zero. Common dual-field multiplication acts freely on nonzero masks and permutes the full 255 weights. After normalizing the last nonzero mask to 1, the triple test for three nonzero masks has \(255^2=65{,}025\) cases. The replay checks all of them and separately checks pairs and marginal axes.

## Upper certificate: every pairwise-compatible quadruple contains a failed triple

All pairwise-compatible assignments are cliques in the labeled graph on (time, rotation). Anchor the earliest time to rotation zero; 9,396 quadruples remain in this gauge. Their distribution under a simultaneous +10 shift of the time window is invariant because the attractor period is 40 and its late histogram has period 10. For each quadruple screen its four triples using normalized character masks \((a,b,1)\) with \(a,b\in\{1,2,3\}\). This leaves only 28 quadruple orbits up to the common rotation and +10 time shift.

For each of those orbits the replay carries one explicit **triple** obstruction, always checked at all 255 nonzero weights. For example in the quadruple \((17,0),(23,0),(25,6),(48,0)\), the triple on \(23,25,48\) has survivor \((5,11,1)\). The exhaustive certificate never needs a four-coordinate character. Hence no quadruple that is pairwise independent can be three-wise independent. Subsets or repetitions of the 255 weights cannot repair a triple character that survives every possible row factor. The result is restricted to a single common rotation schedule, not multiple schedules or the time-dependent field-gain model.

## Exact replay

The last table lists the 28 normalized quadruples, the index of the deleted time (zero-based), and the explicit surviving mask of the remaining triple. All arithmetic is integer Nim and popcount.

```js

const p=new Uint8Array(256);for(let x=1;x<256;x++)p[x]=p[x>>1]^(x&1);
function mul(a,b,n=8){
 if(n===1)return a&b;
 const h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}
const T=Array.from({length:256},(_,w)=>Uint8Array.from({length:256},(_,a)=>{
 let b=0;for(let i=0;i<8;i++)b|=p[mul(w,1<<i)&a]<<i;return b;
}));
const rot=(x,r)=>((x>>r)|(x<<(8-r)))&255;
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
let f=Array.from({length:256},(_,x)=>x);
const A=[];
for(let h=0;h<56;h++){
 if(h>=16){
  const v=new Uint32Array(256*8);
  for(let a=0;a<256;a++)for(let x=0;x<256;x++)v[a*8+(x>>5)]|=p[a&f[x]]<<(x&31);
  A[h]=v;
 }
 f=f.map(x=>rot(x,7)^(x|rot(x,1)));
}
const all=Array.from({length:40},(_,i)=>16+i);
const S24=[17,18,19,20,23,25,27,28,29,30,33,35,37,38,39,40,43,45,47,48,49,50,53,55];
const good=Array.from({length:56},()=>new Int32Array(56));
for(let h of all){
 if(!Array.from({length:255},(_,i)=>T[i+1][1]).some(a=>
   A[h].slice(8*a,8*a+8).reduce((s,x)=>s+pop(x),0)===128))
  throw Error("marginal");
 for(let k of all)if(k>h){
  let m=0;
  for(let r=0;r<8;r++){
   let ok=true;
   for(let a=0;a<256&&ok;a++){
    let any=false;
    for(let w=1;w<256&&!any;w++){
     const x=T[w][a]*8,y=rot(T[w][1],r)*8;let z=0;
     for(let i=0;i<8;i++)z+=pop(A[h][x+i]^A[k][y+i]);
     any=z===128;
    }
    if(!any)ok=false;
   }
   if(ok)m|=1<<r;
  }
  good[h][k]=m;
 }
}

const hist=[];
let H=Array.from({length:256},(_,i)=>i);for(let i=0;i<56;i++){if(i>=16){const a=new Uint8Array(256);for(const x of H)a[x]++;hist.push(String(a));}H=H.map(x=>rot(x,7)^(x|rot(x,1)));}
if(hist.some((x,i)=>i>=10&&x!==hist[i-10]))throw Error("histogram period");
function kills(P,b){
 for(let w=1;w<256;w++){let z=0;
  for(let i=0;i<8;i++){
   let v=0;for(let j=0;j<P.length;j++)v^=A[P[j][0]][8*rot(T[w][b[j]],P[j][1])+i];z+=pop(v);
  }if(z===128)return true;
 }
 return false;
}
function canon(P){
 let key=null,res;
 for(const d of [0,10,20,30]){const L=P.map(([h,r])=>[16+(h-16+d)%40,r]).sort((a,b)=>a[0]-b[0]),r=L[0][1];
  for(const x of L)x[1]=(x[1]-r)&7;
  const k=String(L);if(key===null||k<key){key=k;res=L;}}
 return [key,res];
}
let quads=0;const left=new Map(),C=new Map();
function short(P){
 const [key,L]=canon(P);if(C.has(key))return C.get(key);
 const b=Array.from({length:L.length},()=>1);let fail=false;
 function dfs(i){if(i===L.length-1){fail=!kills(L,b);return;}
  for(let q=1;q<=3&&!fail;q++){b[i]=q;dfs(i+1);}
 }
 dfs(0);C.set(key,fail);return fail;
}
function dfs(L,P){
 if(P.length===4){
  quads++;if(P.some((_,j)=>short(P.filter((_,i)=>i!==j))))return;
  const [key,S]=canon(P);left.set(key,S);return;
 }
 for(let k=0;k<L.length;k++){const [t,r]=L[k];
  dfs(L.slice(k+1).filter(([u,s])=>u>t&&(good[t][u]>>((s-r)&7)&1)),P.concat([[t,r]]));}
}
for(const t of all)dfs(all.filter(u=>u>t).flatMap(u=>Array.from({length:8},(_,r)=>[u,r])).filter(([u,r])=>good[t][u]>>r&1),[[t,0]]);
const hard=[[[[17,0],[23,0],[25,6],[48,0]],0,[5,11,1]],[[[17,0],[23,0],[50,5],[55,1]],1,[4,14,1]],[[[17,0],[25,2],[32,3],[33,7]],0,[2,13,1]],[[[17,0],[25,3],[40,5],[43,7]],0,[10,13,1]],[[[17,0],[25,6],[40,6],[43,7]],0,[2,10,1]],[[[17,0],[25,6],[48,0],[53,3]],0,[6,7,1]],[[[17,0],[28,2],[32,3],[43,6]],2,[1,9,1]],[[[17,0],[28,2],[40,2],[45,4]],0,[11,15,1]],[[[17,0],[28,2],[43,6],[45,4]],0,[4,6,1]],[[[17,0],[28,6],[32,3],[40,1]],2,[6,9,1]],[[[17,0],[28,6],[32,3],[40,5]],2,[10,2,1]],[[[17,0],[28,6],[40,5],[45,4]],0,[1,14,1]],[[[17,0],[30,3],[32,3],[48,2]],2,[11,13,1]],[[[17,0],[32,1],[35,3],[50,5]],0,[6,2,1]],[[[17,0],[32,1],[40,3],[45,1]],0,[5,4,1]],[[[17,0],[32,3],[40,1],[45,7]],0,[5,4,1]],[[[17,0],[32,3],[40,1],[48,6]],2,[2,10,1]],[[[17,0],[32,3],[40,5],[45,7]],0,[5,4,1]],[[[17,0],[32,3],[40,5],[48,2]],1,[8,13,1]],[[[17,0],[32,3],[40,5],[48,6]],2,[2,10,1]],[[[17,0],[32,3],[43,6],[45,7]],0,[6,11,1]],[[[17,0],[33,3],[45,4],[48,6]],0,[1,8,1]],[[[18,0],[20,0],[25,0],[32,1]],0,[5,8,1]],[[[18,0],[22,5],[25,7],[33,4]],0,[5,13,1]],[[[18,0],[30,7],[33,0],[35,6]],0,[9,12,1]],[[[18,0],[35,2],[42,7],[43,4]],3,[10,6,1]],[[[20,0],[22,1],[33,4],[45,3]],0,[5,11,1]],[[[20,0],[23,1],[45,2],[52,2]],1,[6,7,1]]];
if(quads!==9396||left.size!==28||hard.length!==28)throw Error("quad census");
for(const [P,j,b] of hard)if(!left.delete(String(P))||kills(P.filter((_,i)=>i!==j),b))throw Error("larger-mask witness");
if(left.size)throw Error("unwitnessed");
const S=[[17,0],[25,6],[48,0]];
for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)if(!(good[S[i][0]][S[j][0]]>>((S[j][1]-S[i][1])&7)&1))throw Error("lower pair");
for(let a=1;a<256;a++)for(let b=1;b<256;b++)if(!kills(S,[a,b,1]))throw Error("lower triple");
console.log({quads,exceptionCertificates:hard.length,exactTripleMasks:65025});

```
