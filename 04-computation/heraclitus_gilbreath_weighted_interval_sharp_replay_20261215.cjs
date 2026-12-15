function primeRow(){
 const p=191913031,L=p-30000,H=p+30000,c=new Uint8Array(H-L+1);
 for(let q=2;q*q<=H;q++){let prime=true;for(let d=2;d*d<=q;d++)if(q%d===0){prime=false;break}if(!prime)continue;for(let j=Math.ceil(L/q)*q;j<=H;j+=q)c[j-L]=1}
 const P=[];for(let x=L;x<=H;x++)if(!c[x-L])P.push(x);
 const k=P.indexOf(p);if(k<200)throw Error('anchor');
 const depth=172,lo=38,hi=68;
 let row=P.slice(k+lo-depth,k+hi+1);
 for(let t=0;t<depth;t++)row=row.slice(1).map((v,i)=>Math.abs(v-row[i]));
 return {row,lo};
}
function apex(x){while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x[0]}

const ok=(v,m)=>{if(!v)throw Error(m)};
const cool=[199,190,187,185,190,187,190,187], cl=[0,1,2,3,1,2,1,2];
const {row,lo}=primeRow(), b=row.slice(38-lo,67-lo);
const I=b.flatMap((v,j)=>v===0||v===4?[j]:[]);
const addr=[44,46,48,50].map(j=>j-38);
const vals=(A,D,B,C)=>Array.from({length:8},(_,z)=>A*(z&1)-B*(z>>1&1)-C*(z>>2&1));
function works(A,D,B,C,lab){
 const S=vals(A,D,B,C);
 return S.every((x,i)=>S.every((y,j)=>lab[i]===lab[j]||(x!==y&&Math.abs(x-y)!==D)));
}
const late=[0,1,1,1,1,1,1,1], maxResult=[];
for(let M=1;M<=6;M++){
 let x=0,y=0,alpha=Infinity;
 for(let A=1;A<=M;A++)for(let D=1;D<=M;D++)for(let B=1;B<=M;B++)for(let C=1;C<=M;C++){
  if(works(A,D,B,C,late))x++;
  if(works(A,D,B,C,cl)){y++;alpha=Math.min(alpha,new Set(vals(A,D,B,C).flatMap(v=>[v,v+D])).size)}
 }
 maxResult.push([M,x,y,isFinite(alpha)?alpha:null]);
 ok((x>0)===(M>=4)&&(y>0)===(M>=6),"coefficient caps");
 if(M===6)ok(y===18&&alpha===13,"optimal alphabet replay");
}
const C=new Map(), lateMap=new Map();
for(let m=0;m<2**I.length;m++){
 let x=b.slice();I.forEach((j,i)=>{if(m>>i&1)x[j]=4-x[j]});
 const code=+(x[6]!==b[6])+2*+(x[10]!==b[10])+4*+(x[12]!==b[12]);
 const w=[1,6,2,3], w2=[2,1,4,4];
 const read=addr.reduce((v,j,i)=>v+w[i]*x[j],0)/4, l=addr.reduce((v,j,i)=>v+w2[i]*x[j],0)/4;
 let first=172,t=x.slice();while(t.some(v=>v>4)){t=t.slice(1).map((v,i)=>Math.abs(v-t[i]));first++}
 ok(first===cool[code],"cooling date");
 if(C.has(read))ok(C.get(read)===first,"cooling collision");C.set(read,first);
 if(lateMap.has(l))ok(lateMap.get(l)===(code===0),"late collision");lateMap.set(l,code===0);
}
ok(C.size===13&&works(2,1,4,4,late),"constructive weights");
console.log(JSON.stringify({completions:2**I.length,maxResult,alphabet:[...C].sort((a,b)=>a[0]-b[0])}));
