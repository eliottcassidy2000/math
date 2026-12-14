"use strict";
const MAX=20000000,s=new Int32Array((MAX>>2)+1000),co=new Uint8Array((MAX>>1)+1);
for(let p=2;p*p<s.length;p++)if(!s[p])for(let a=p*p;a<s.length;a+=p)if(!s[a])s[a]=p;
for(let p=3;p*p<=MAX;p+=2)if(!co[p>>1])for(let a=p*p;a<=MAX;a+=2*p)co[a>>1]=1;
const prime=p=>p===2||(p>2&&p%2===1&&!co[p>>1]);
function residues(p,q){let N=(p+q)/4,R=new Set([1]);while(N>1){const u=s[N]||N;N/=u;R=new Set([...R,...Array.from(R,x=>x*u%q)]);}return R;}
function succeeds(p,q){const R=residues(p,q);return Array.from(R).some(t=>R.has(q-t)||R.has((q-p%q)*t%q));}
function classify(p,q){let N=(p+q)/4,v=[];while(N>1){const u=s[N]||N;N/=u;if(u%q!==1)v.push(u%q);}v.sort((a,b)=>a-b);
 const squares=new Set(Array.from({length:q-1},(_,i)=>(i+1)**2%q));
 const exceptions=q===11?["2,3","3,6","2,3,6"]:["2,3,5","2,3,14","2,3,5,14"];
 return v.every(x=>squares.has(x))?"S":exceptions.includes(v.join())?"X":"Y";
}
let rows=[];for(let p=841;p<=MAX;p+=840)if(prime(p))rows.push(p);
const counts={},pairs=[],before=[];
for(const p of rows){
 const id=[11,23].map(q=>{const k=classify(p,q);if((k==="Y")!==succeeds(p,q))throw Error("row mismatch "+p+" "+q);return k;}).join("");
 counts[id]=(counts[id]||0)+1;if(id==="XX")pairs.push(p);
}
for(let q=3;q<=467;q+=4)if(q===3||(prime(q)&&prime((q-1)/2))){rows=rows.filter(p=>!succeeds(p,q));before.push([q,rows.length,rows.length<=6?rows.slice():null]);}
const checks=[[193201n,48303n,848393892n,54636849442764n],[1915201n,478812n,19511110188n,18683848871583894n]];
for(const [p,x,y,z] of checks)if(!(x<y&&y<z)||4n*x*y*z!==p*(x*y+x*z+y*z))throw Error("decomposition");
if(rows.length||pairs.length!==7||pairs[0]!==1915201||before.at(-1)[0]!==467||before.at(-2)[2].join()!=="18779041"||before[3][1]!==290)throw Error("census");
console.log({counts,pairs,before});
