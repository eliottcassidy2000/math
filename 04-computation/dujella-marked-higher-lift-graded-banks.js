
const root=[-18326158656,9384104640,8942054015];
const xx=[8752256120,-11262980160,14573045640,-4944920640,root[0]];
const yy=[-569942016468520,-1716543211675680,-981675758596400,1639815069851040,0];
const h0=[[2188064030n,-7124272297330n],[-2815745040n,-214568724545880n],[3643261410n,-122557804465830n],[-1236230160n,203972501847720n]].map(([x,y])=>Number(8n*y+4n*x));
function G(p){const m=x=>(x%p+p)%p;const rootp=root.map(m),A2=m(-rootp.reduce((u,v)=>u+v)),A4=m(rootp[0]*rootp[1]+rootp[0]*rootp[2]+rootp[1]*rootp[2]);const f=x=>rootp.reduce((u,r)=>m(u*(x-r)),1);
const inverses=[0];for(let i=1;i<p;i++)for(let j=1;j<p;j++)if(m(i*j)===1){inverses[i]=j;break;}
function add(P,Q){if(!P)return Q;if(!Q)return P;const [x,y]=P,[z,t]=Q;if(x===z&&m(t+y)===0)return null;let s=x===z?m((3*x*x+2*A2*x+A4)*inverses[m(2*y)]):m((t-y)*inverses[m(z-x)]);const a=m(s*s-A2-x-z);return [a,m(s*(x-a)-y)];}
const pts=[null];for(let i=0;i<p;i++)for(let j=0;j<p;j++)if(m(j*j)===f(i))pts.push([i,j]);const ref=xx.map((x,i)=>[m(x),m(i===4?0:h0[i])]);
const Q=Array.from({length:32},(_,mask)=>ref.reduce((acc,P,i)=>mask&(1<<i)?add(acc,P):acc,null));
const dbl=(u,k)=>{for(let j=0;j<k;j++)u=add(u,u);return u};
function blind(k){const S=new Set(pts.map(x=>JSON.stringify(dbl(x,k))));return Q.reduce((a,P,i)=>S.has(JSON.stringify(dbl(P,k-1)))?a|(1n<<BigInt(i)):a,0n);}
return {p,n:pts.length,blind,exponent:(()=>{for(let i=0;i<8;i++)if(pts.every(P=>dbl(P,i)===null))return i;return null})()};}
const par=x=>{let n=0;while(x){n^=1;x&=x-1;}return n;};
function dyad(k){let S=0n;
for(let m=0;m<32;m++){if(k===2||k===3){if(m&16)continue;}if(k>=4&&m&24)continue;
const rows=(k===1?[5,17,10]:k<=3?[5,10]:[5]); // forms annihilating T2, or both T2 and T8
if(rows.every(r=>!par(m&r)))S|=1n<<BigInt(m);}
return S;
}
function scan(Gs,use2,k){const dim=k===1?5:k<=3?4:3;let z=use2?dyad(k):(1n<<BigInt(1<<dim))-1n;
for(const g of Gs)z&=g.blind(k);
return Array.from({length:1<<dim},(_,x)=>x).filter(x=>z&(1n<<BigInt(x)));
}

const assert=require("node:assert/strict");
const x=[11,53,59,73,67,71].map(G);
const tests=[[[],[53,59,73],[[0],[0],[0,15],[0,7],[0,2,5,7]]], [[],[53,59,73,11],[[0],[0],[0],[0,7],[0,2,5,7]]], [[],[53,59,73,67],[[0],[0],[0],[0],[0,5]]], [[],[53,59,73,67,71],[[0],[0],[0],[0],[0]]], [[2],[11],[[0],[0,5],[0,5],[0,2,5,7],[0,2,5,7]]]];
for(const [d,p,out] of tests){const a=out.map((_,i)=>scan(x.filter(g=>p.includes(g.p)),Boolean(d.length),i+1));assert.deepEqual(a,out);console.log(d.concat(p),JSON.stringify(a));}
