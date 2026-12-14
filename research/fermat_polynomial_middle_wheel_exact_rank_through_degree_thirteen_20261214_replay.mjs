const witness={"3":[0],"5":[0,0,1],"7":[0,1,0,1],"11":[0,1,0,0,0,1],"13":[0,12,2,2,0,0,1],"17":[0,8,8,16,15,9,5,0,1],"19":[0,12,17,8,3,18,2,16,0,1],"23":[0,21,4,17,9,8,3,21,0,6,0,1]};
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q!==0);
const mod=(a,p)=>(a%p+p)%p;
const evalp=(b,x,p)=>b.reduceRight((v,a)=>mod(v*x+a,p),0);
for(const [sp,b] of Object.entries(witness)){const p=+sp;const hits=new Set(Array.from({length:p},(_,x)=>evalp(b,x,p)));if(hits.size!==p-2)throw Error("local "+p);}
function crt(rs){
 let x=0n,Q=1n;
 for(const [p,r] of rs){const pp=BigInt(p);let k=0n;while(mod(x+k*Q,pp)!==BigInt(r))k++;x+=k*Q;Q*=pp;}
 return x?x:x+Q;
}
function replay(d,N){
 const ps=Array.from({length:N+3},(_,i)=>i).filter(prime),b=[];
 for(let i=0;i<=d;i++)b.push(crt(ps.map(p=>[p,p===N+2?Number(i===1):p<=2*d+1&&p>=3?(witness[p]?.[i]??0):0])));
 const joint=[];
 for(const p of ps){const h=p-new Set(Array.from({length:N},(_,j)=>evalp(b.map(x=>Number(x%BigInt(p))),j,p))).size;if(!h)throw Error("veto");if(h===2)joint.push(p);}
 const expected=ps.filter(p=>(p>=3&&p<=2*d+1)||p===N+2);
 if(joint.join()!==expected.join())throw Error("rank");
 return {d,N,joint,rank:3**joint.length};
}
const rows=[];for(let d=2;d<=13;d++){let n=2*d+1;while(!prime(n+2))n++;rows.push(replay(d,n),replay(d,n+1));}
console.log(JSON.stringify(rows,null,2));
