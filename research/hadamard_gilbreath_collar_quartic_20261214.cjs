const H=[0,6,14,24,32,42,50,56,60,62,66,72,80,90,92,102,104,114,122,132,134,144,146,156,164,174,182,192,200,210,212,216], Z=[-34,-28,-24,-18,-10,-6,224,234,240,242,246,252,254,260,266,270,276,284];
const Y=1500,P=[];for(let p=2;p<=Y;p++)if(P.every(q=>p%q))P.push(p);
const C=[[],[-1,1],[1,-2,1],[-1,3,-3,1],[1,-4,6,-4,1]];
const f=(m,c,s)=>{let a=1n,b=1n;for(let j=0;j<=c;j++){const e=C[c][j]*s,t=BigInt(m-j)**BigInt(Math.abs(e));if(e>0)a*=t;else b*=t;}return [a,b];};
const mod=(x,p)=>(x%p+p)%p,A=P.filter(p=>p<=318).map(p=>{const R=new Set(H.map(h=>mod(h,p)));return [p-R.size,Z.map(z=>R.has(mod(z,p))?-1:mod(z,p))]});
let tn=1n,td=1n;for(const p of P.filter(p=>p>318)){const [a,b]=f(p-32,4,1);tn*=a;td*=b;}
const w=BigInt(Y-36)**3n,rows=[];
for(let a=0;a<18;a++)for(let b=a+1;b<18;b++)for(let c=b+1;c<18;c++)for(let d=c+1;d<18;d++){
 const I=[a,b,c,d];let n=1n,r=1n;
 for(const [m,v] of A){const u=I.map(i=>v[i]),l=new Set(u.filter(x=>x!==-1)).size;if(l>=m)throw Error("inadmissible");if(u.includes(-1))continue;const [x,y]=f(m,l,(-1)**(4-l));n*=x;r*=y;}
 const pos=n*tn*(w-2n)>r*td*w;if(!pos&&n*tn>=r*td)throw Error("unresolved tail");rows.push({key:I.map(i=>Z[i]).join(),n,r,pos});
}
rows.sort((a,b)=>a.n*b.r<b.n*a.r?-1:a.n*b.r>b.n*a.r?1:0);
if(rows.length!==3060||rows.filter(r=>r.pos).length!==344||rows[0].key!=="-34,-18,224,240"||rows.at(-1).key!=="-6,242,252,284")throw Error("census");
console.log({positive:344,negative:2716,min:rows[0].key,max:rows.at(-1).key});
