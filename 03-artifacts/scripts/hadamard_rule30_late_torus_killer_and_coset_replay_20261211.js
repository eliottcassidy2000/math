const AH=[17,18,19,20,23,25,27,28,29,30,33,35,37,38,39,40,43,45,47,48,49,50,53,55];
const PH=[
 [0,7,5,2,0,5,7,2,4,7,7,6,2,1,7,0,2,3,2,4,6,5,1,0],
 [0,5,0,0,4,4,4,2,3,3,1,3,2,5,5,5,7,5,5,6,6,6,0,6],
 [0,2,3,3,5,1,6,3,1,7,6,3,5,1,6,6,5,6,4,0,0,2,2,0]
];
const p=new Uint8Array(256);
for(let x=1;x<256;x++)p[x]=p[x>>1]^(x&1);
function mul(a,b,n=8){
 if(n===1)return a&b;
 const h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}
const T=Array.from({length:256},(_,w)=>Uint8Array.from({length:256},(_,a)=>{
 let v=0;for(let i=0;i<8;i++)v|=p[mul(w,1<<i)&a]<<i;return v;
}));
const rot=(x,r)=>((x>>r)|(x<<(8-r)))&255;
function pop(x){
 x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);
 return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;
}
const A=[];let f=Array.from({length:256},(_,x)=>x);
for(let h=0;h<=55;h++){
 const z=new Uint32Array(256*8);
 for(let a=0;a<256;a++)for(let x=0;x<256;x++)z[8*a+(x>>5)]|=p[a&f[x]]<<(x&31);
 A[h]=z;f=f.map(x=>rot(x,7)^(x|rot(x,1)));
}
let powers=[];for(let g=2;g<256;g++){powers=[1];for(let i=1;i<255;i++)powers.push(mul(powers[i-1],g));if(new Set(powers).size===255)break;}
if(new Set(powers).size!==255)throw Error("primitive");


const fixtures=[
 [20,49,3,0,[23,59,93,244]],
 [29,39,2,1,[12,87,205,236]],
 [19,30,2,2,[8,159,193,229]]
];
for(const [t,s,a,b0,ks] of fixtures){
 const i=AH.indexOf(t),j=AH.indexOf(s), found=[];
 for(let b=0;b<3;b++)for(let k=0;k<255;k++){
  const w=powers[k],x=T[w][a]*8,y=rot(T[w][1],(PH[b][j]-PH[b][i])&7)*8;
  let v=0;for(let z=0;z<8;z++)v+=pop(A[t][x+z]^A[s][y+z]);
  if(v===128)found.push(b*255+k);
 }
 if(String(found)!==String(ks.map(k=>b0*255+k)))throw Error("fixture");
}

{

const n=15,F=(1<<15)-1, pop15=x=>{let n=0;while(x){x&=x-1;n++;}return n};
const rot15=(x,r)=>((x<<r)|(x>>>(15-r)))&F;
const cover=[];
for(let x=0;x<=F;x++)if(pop15(x)===8&&(x|rot15(x,1))===F)cover.push(x);
const adj=new Map;
for(let x=0;x<=F;x++)if(pop15(x)===4)adj.set(x,cover.filter(y=>(x&y)===x).map(y=>y^x));
let reps=0,works=0,witness=[];
for(const x of adj.keys()){
 if(Array.from({length:14},(_,i)=>rot15(x,i+1)).some(z=>z<x))continue;reps++;
 let at=new Map([[x,[]]]);
 for(let k=0;k<17;k++){
  const a=new Map;for(const [y,p] of at)for(const z of adj.get(y))if(!a.has(z))a.set(z,p.concat(y));at=a;
 }
 if(at.has(rot15(x,10))){works++;if(!witness.length)witness=at.get(rot15(x,10));}
}
function exp(x,u,v){return x.flatMap((a,j)=>Array.from({length:15},(_,i)=>i).filter(i=>a>>i&1).map(i=>(u*j+v*i)%255));}
console.log({cover:cover.length,reps,works,witness,tests:[[185,221],[70,34]].map(([u,v])=>{const S=exp(witness,u,v), C=new Set(S.flatMap(x=>[x,x+u,x+v,x+u+v].map(y=>y%255)));return [S.length,C.size];})});

}
const d=5, F=(1<<d)-1, N=1<<(3*d), bad=new Uint8Array(N), raw=new Set;
for(let i=0;i<AH.length;i++)for(let j=i;j<AH.length;j++)for(let a=0;a<(i===j?1:256);a++){
 let mask=0;
 for(let b=0;b<3;b++){
  const ph=(PH[b][j]-PH[b][i])&7;
  for(let r=0;r<d;r++)for(let k=r;k<255;k+=d){
   const w=powers[k],x=T[w][a]*8,y=rot(T[w][1],ph)*8;
   let v=0;for(let z=0;z<8;z++)v+=pop(A[AH[i]][x+z]^A[AH[j]][y+z]);
   if(v===128){mask|=1<<(b*d+r);break;}
  }
 }
 if(!mask)throw Error("no killer");
 raw.add(mask);
}
const C=new Set;
for(let m of raw)for(let s=0;s<d;s++){
 C.add(m); let u=0;for(let b=0;b<3;b++){const x=m>>>(b*d)&F;u|=((x<<1&F)|(x>>>(d-1)))<<(b*d);}m=u;
}
for(const x of C)bad[x]=1;
for(let i=0;i<3*d;i++)for(let x=0;x<N;x++)if(x>>i&1)bad[x]|=bad[x^(1<<i)];
let best=3*d+1,banks=[];
for(let x=0;x<N;x++)if(!bad[(N-1)^x]&&pop(x)<=best){
 if(pop(x)<best){best=pop(x);banks=[];}
 banks.push(x);
}
const out={g:powers[1],constraints:C.size,minimum:best,rows:51*best,numBanks:banks.length,ex: banks.slice(0,5).map(x=>Array.from({length:3},(_,b)=>Array.from({length:d},(_,r)=>r).filter(r=>x>>(b*d+r)&1)))};
console.log(out);
if(out.minimum!==10||out.constraints!==7237||out.numBanks!==210)throw Error("quotient quotient");
