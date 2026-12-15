
const q=5,Mod=x=>(x%q+q)%q;
const pts=Array.from({length:125},(_,i)=>[i%q,Math.floor(i/q)%q,Math.floor(i/q/q)]);
const idx=p=>p[0]+q*p[1]+q*q*p[2],dot=(a,b)=>Mod(a.reduce((s,x,i)=>s+x*b[i],0));
const dirs=pts.filter(x=>x.find(t=>t!==0)===1),lines=[];
for(const u of dirs){const k=u.findIndex(Boolean);for(const p of pts)if(p[k]===0)lines.push(Array.from({length:q},(_,i)=>idx(p.map((v,j)=>Mod(v+i*u[j])))));}
const planes=[];
for(let i=0;i<dirs.length;i++)for(let b=0;b<q;b++){
 const P=pts.map((x,j)=>dot(x,dirs[i])===b?j:-1).filter(x=>x>=0), S=new Set(P);
 for(let h=0;h<lines.length;h++)if(lines[h].every(j=>S.has(j))){
  const T=P.filter(x=>!lines[h].includes(x));let mask=0n;
  for(const j of T)mask|=1n<<BigInt(j);
  planes.push({i,b,h,T,mask});
 }
}
function occ(T){const S=new Set(T);return Uint8Array.from(lines,L=>L.reduce((n,i)=>n+S.has(i),0));}
const A=planes.find(p=>p.T.every(i=>pts[i][2]===0&&pts[i][0]!==0)),a=occ(A.T);
const C=planes.filter(B=>(B.mask&A.mask)===0n).map(B=>({...B,o:occ(B.T)}));
const hist={},best={},bin=[0,0,0,1,4,10];let pairs=0;
for(let i=0;i<C.length;i++)for(let j=0;j<i;j++){
 const B=C[i],D=C[j];if(B.mask&D.mask)continue;
 let t=0,two=0;
 for(let k=0;k<a.length;k++){
  const x=a[k],y=B.o[k],z=D.o[k];t+=bin[x+y+z];
  two+=(x*(y*(y-1)+z*(z-1))+y*(x*(x-1)+z*(z-1))+z*(x*(x-1)+y*(y-1)))/2;
 }
 const mode=new Set([A.i,B.i,D.i]).size;
 const key=mode+','+(t-420)+','+two;
 hist[key]=(hist[key]??0)+1;pairs++;
 if(!best[mode]||t<best[mode].t)best[mode]={t,two,B:[B.i,B.b,B.h],D:[D.i,D.b,D.h]};
}
const G=(x,y,z)=>idx([x,y,z]);
const example=(pencil)=>{const Z=[];
for(let a=1;a<5;a++)for(let b=0;b<5;b++){
 Z.push(G(a,b,0),pencil?G(0,b,a):G(a,b,1),pencil?G(Mod(3*a),b,Mod(3*a)):G(a,b,2));
}
const expected=occ(Z).reduce((t,k)=>t+bin[k],0);
if(new Set(Z).size!==60||expected!==720)throw Error("marked extremizer");
for(let i=0;i<Z.length;i+=3){
 const [U,V,W]=Z.slice(i,i+3).map(j=>pts[j]);
 if(W.some((w,j)=>w!==Mod(pencil?3*(U[j]+V[j]):2*V[j]-U[j])))throw Error("genuine transversal lost");
}
};example(false);example(true);
if(lines.length!==775||planes.length!==4650||C.length!==415||pairs!==9625||
best[1].t!==720||best[2].t!==870||best[3].t!==720||
hist["1,300,0"]!==30||hist["3,300,0"]!==10)throw Error("census");
console.log(JSON.stringify({lines:lines.length,planes:planes.length,candidates:C.length,pairs,best,hist}));
