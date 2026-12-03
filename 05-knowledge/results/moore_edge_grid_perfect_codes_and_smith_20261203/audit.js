
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
const range=n=>Array.from({length:n},(_,i)=>i);
function petersen(){const V=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push([i,j]);return V.map(a=>new Set(V.flatMap((b,j)=>a.every(x=>!b.includes(x))?[j]:[])));}
function hosi(){
 const G=range(50).map(()=>new Set());const pair=(i,j)=>{G[i].add(j);G[j].add(i);};
 for(let i=0;i<5;i++)for(let x=0;x<5;x++){pair(5*i+x,5*i+(x+1)%5);pair(25+5*i+x,25+5*i+(x+2)%5);for(let j=0;j<5;j++)pair(5*i+x,25+5*j+(x+i*j)%5);}
 return G;
}
function rank(A,p){
 const mod=x=>(x%p+p)%p;const B=A.map(r=>r.map(mod));let k=0;
 for(let j=0;j<B[0].length;j++){
  let i=k;while(i<B.length&&!B[i][j])i++;if(i===B.length)continue;
  [B[i],B[k]]=[B[k],B[i]];
  const inv=range(p).find(x=>mod(x*B[k][j])===1);
  for(let l=k+1;l<B.length;l++){const x=mod(B[l][j]*inv);if(x)for(let h=j;h<B[l].length;h++)B[l][h]=mod(B[l][h]-x*B[k][h]);}
  k++;
 }
 return k;
}
function mul(A,B){return A.map((r,i)=>B[0].map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0)));}
const sub=(A,B)=>A.map((r,i)=>r.map((x,j)=>x-B[i][j]));
for(const G of [petersen(),hosi()]){
 const v=0,w=[...G[v]][0],R=[...G[v]].filter(x=>x!==w),C=[...G[w]].filter(x=>x!==v),q=R.length;
 const Z=R.flatMap(a=>C.map(b=>{
  const S=[...G[a]].filter(x=>G[b].has(x));eq(S.length,1);return S[0];
 }));
 eq(new Set(Z).size,q*q);
 const M=Z.map(a=>Z.map(b=>+(a===b||G[a].has(b))));
 const F=M.map((r,i)=>r.map((_,j)=>1+(i===j?q:0)-(Math.floor(i/q)===Math.floor(j/q)?1:0)-(i%q===j%q?1:0)));
 eq(sub(mul(M,M),M),F);
 for(const row of M){for(let i=0;i<q;i++){eq(row.slice(i*q,(i+1)*q).reduce((a,b)=>a+b,0),1);eq(row.filter((_,j)=>j%q===i).reduce((a,b)=>a+b,0),1);}}
 const P=q===2?[2]:[2,3];const ranks=P.map(p=>rank(M,p));eq(ranks,q===2?[2]:[26,19]);
 // Brute force every perfect code by branching on the least populated uncovered vertex.
 const T=M.map(r=>r.flatMap((x,i)=>x?[i]:[])),present=new Set(range(q*q)),codes=[];
 function exact(list){
  if(!present.size){codes.push(list.slice().sort((a,b)=>a-b));return;}
  let choose=null;
  for(const v of present){const opts=T[v].filter(s=>T[s].every(x=>present.has(x)));if(choose===null||opts.length<choose.length){choose=opts;if(!choose.length)return;}}
  for(const s of choose){for(const x of T[s])present.delete(x);exact([...list,s]);for(const x of T[s])present.add(x);}
 }
 exact([]);eq(codes.length,2*q);eq(codes.every(S=>S.every(x=>x%q===S[0]%q)||S.every(x=>(x/q|0)===(S[0]/q|0))),true);
 console.log({order:G.length,ranks,perfectCodes:codes.length});
}
const q=56,w=q*q-(2*q-1),plus=(q*q-q+7*w)/15,minus=w-plus;
const n2=minus+2*q-2,n7=plus+2*q-2,nz=w+1,n8nz=nz-n2,n7nz=nz-n7;
eq([w,plus,minus,n2,n7,n8nz,n7nz],[3025,1617,1408,1518,1727,1508,1299]);
const s=[n2,n8nz-n7nz,n7nz,2*q-2];
eq(s,[1518,209,1299,110]);console.log({moore57Smith:{1:s[0],8:s[1],56:s[2],0:s[3]}});
