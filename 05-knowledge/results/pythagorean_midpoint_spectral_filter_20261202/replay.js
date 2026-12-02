const check=(b)=>{if(!b)throw Error("replay failed");};
const phi=([a,b])=>[a*a-b*b,2*a*b,a*a+b*b];
const norm=([x,y,t])=>t*t-x*x-y*y;
const mid=(u,v)=>phi(u).map((x,j)=>(x+phi(v)[j])/2);
const H=120, B=Math.floor(Math.sqrt(2*H)), rays=[];
for(let a=0;a<=B;a++)for(let b=-B;b<=B;b++)if((a||b>0)&&(a+b)%2!==0)rays.push([a,b]);
let map=new Map();
for(let i=0;i<rays.length;i++)for(let j=i+1;j<rays.length;j++){
 const u=rays[i],v=rays[j],D=u[0]*v[1]-u[1]*v[0],p=mid(u,v);
 check(norm(p)===D*D);if(Math.abs(D)===1&&p[2]<=H){let k=p.join();check(!map.has(k));map.set(k,1);}
}
let c=0;for(let t=1;t<=H;t++)for(let x=-t;x<=t;x++)for(let y=-t;y<=t;y+=1)if(y%2===0&&norm([x,y,t])===1){check(map.has([x,y,t].join()));c++;}
check(c===map.size);check(mid([2,1],[3,2]).join()==="4,8,9");console.log({H,c});
const base=[0,1,8,9,64,65,72,73];
const prime=n=>{if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;};
let S=[];
for(let a=1;a<=160;a++){const s=base.map(d=>a+d).filter(p=>p%4===1&&prime(p));if(s.length>S.length)S=s;}
for(const x of S)for(const y of S)if(S.includes((x+y)/2))check(x===y);
console.log({S,slots:512,labels:S.reduce((a,d)=>a+512-2*d,0)});
