// node replay.js
// Visit only binary annihilator families, then test their subsets over Q.
const T=[];
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)for(let k=j+1;k<8;k++){
 const row=Array.from({length:7},(_,l)=>Number(l===i||l===j||l===k)-Number(k===7));
 T.push({idx:[i+1,j+1,k+1],row,bits:row.reduce((b,x,i)=>b+((x&1)<<i),0)});
}
const P=1009,m=x=>((x%P)+P)%P,inv=Array(P).fill(0);
inv[1]=1;for(let j=2;j<P;j++)inv[j]=m(-Math.floor(P/j)*inv[P%j]);
function rank(A){
 const piv=[];
 for(const {row} of A){let e=row.slice();
  for(let i=0;i<7;i++)if(e[i]){
   if(!piv[i]){const w=inv[m(e[i])];piv[i]=e.map(x=>m(x*w));break;}
   const w=e[i];for(let j=i;j<7;j++)e[j]=m(e[j]-w*piv[i][j]);
  }
 }
 return piv.filter(Boolean).length;
}
const par=Array(128).fill(0);for(let x=1;x<128;x++)par[x]=(x&1)^par[x>>1];
const bit=Array.from({length:128},(_,i)=>1n<<BigInt(i));
let cur=new Map([[1n,{span:[0],bas:[]}]]);const expected=[0,127,2667,11811,11811,2667,127,1];
const zeros=[0,26,12,8,4,2,1,0];
for(let d=1;d<=7;d++){
 const next=new Map();
 for(const [mask,{span,bas}] of cur){let gen=0n;
  for(let x=1;x<128;x++){
   if((mask|gen)&bit[x])continue;
   const cos=span.map(y=>x^y);let z=0n;
   for(const y of cos)z|=bit[y];gen|=z;
   const key=mask|z;
   if(!next.has(key))next.set(key,{span:span.concat(cos),bas:bas.concat(x)});
  }
 }
 cur=next;if(cur.size!==expected[d])throw Error("binary space count");
 if(d===1)continue; // The first weight is the earlier hand proof.
 let max=0,witness=[];
 for(const {bas} of cur.values()){
  const Z=T.filter(t=>bas.every(x=>!par[x&t.bits]));
  function visit(A,idx){
   if(A.length+Z.length-idx<=max||rank(A)>7-d)return;
   if(A.length>max){max=A.length;witness=A.map(t=>t.idx);}
   if(idx<Z.length){visit(A.concat(Z[idx]),idx+1);visit(A,idx+1);}
  }
  if(Z.length>max)visit([],0);
 }
 if(max!==zeros[d])throw Error("incorrect zero cap "+d);
 console.log(JSON.stringify({d,binarySpaces:cur.size,commonZeros:max,weight:56-max,witness}));
}
