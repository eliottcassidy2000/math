function opt(t,c){
const m=new Map(); 
function yes(l,c,q){const live=l.filter(x=>x<=t);if(live.length<2)return true;if(q<=0)return false;if(live.length===2){let [x,y]=l.map((v,i)=>v<=t?i:-1).filter(i=>i>=0);const need=2*t+1-l[x]-l[y];return need<=q&&need<=c[x]+c[y];}
 const k=l.map((x,i)=>x+":"+c[i]).sort().join()+"/"+q;
 if(m.has(k))return m.get(k);let v=false;
 for(let i=0;i<3&&!v;i++)if(c[i]){let C=c.slice();C[i]--;v=[0,1].every(b=>yes(l.map((w,j)=>Math.min(t+1,w+(b!==+(i===j)))),C,q-1));}m.set(k,v);return v;
}const d=2*t+1;if(c[0]+c[1]<d||c[0]+c[2]<d||c[1]+c[2]<d)return -1;const x=c.map(v=>Math.min(v,d));let b=0;for(let s of x)b+=s;let a=0;while(a<b){let n=(a+b)>>1;if(yes([0,0,0],x,n))b=n;else a=n+1;}return a;
}
const test=(x)=>{if(!x)throw Error("clock inventory check");};
function calc(r,c,e){const s=e+1,U=Math.min(...c.map((x,i)=>x-r[i]));
 for(let i=0;i<r.length;i++)for(let j=0;j<i;j++)if(c[i]+c[j]<r[i]+r[j]+s)return[-1,-1];
 const k=r.length,R=r.reduce((a,b)=>a+b,0);
 return [R+e+k-1,R+Math.max(Math.floor(s/2)+(k-1)*Math.ceil(s/2),(k-1)*s-(k-2)*U)];
}
for(let t=0;t<=4;t++)for(let a=0;a<=2*t+1;a++)for(let b=a;b<=2*t+1;b++)for(let c=b;c<=2*t+1;c++)test(opt(t,[a,b,c])===calc([t,t,t],[a,b,c],0)[0]);
const bank=[[6,7,8,13,15,17,22,23,24,25],[1,2,3,10,18,26],[5,9,19]];
const deadlines=Array.from({length:5},(_,t)=>Array.from({length:32},(_,i)=>i+1).find(h=>calc([t,t,t],bank.map(x=>x.filter(j=>j<=h).length),0)[0]>=0));
test(deadlines.join()==="5,7,9,18,26");test(calc([4,4,4],bank.map(x=>x.length),0).join()==="14,15");
