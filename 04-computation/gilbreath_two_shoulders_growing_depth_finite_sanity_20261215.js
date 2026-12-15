function find(N,m){const sieve=new Uint8Array(N+1),p=[];
 for(let i=2;i<=N;i++)if(!sieve[i]){p.push(i);for(let j=i*i;j<=N;j+=i)sieve[j]=1;}
 let best=-Infinity,ret=null;
 for(let i=1;i+m+1<p.length;i++){
   const left=p[i]-p[i-1],right=p[i+m+1]-p[i+m],H=p[i+m]-p[i];
   const s=Math.min(left,right)-m*H;
   if(s>best){best=s;ret={p:p.slice(i-1,i+m+2),m,H,left,right,s};}
 }
 return ret;
}
function replay(x) {
 let row=x.p.slice(1).map((p,i)=>p-x.p[i]),a=row.shift(),b=row.pop();
 let r=row.slice(),L=a,R=b;const path=[];
 while(r.length){L-=r[0];R-=r.at(-1);
  row=row.slice(1).map((p,i)=>Math.abs(p-row[i]));
  [a,b]=[a-r[0],b-r.at(-1)];r=r.slice(1).map((p,i)=>Math.abs(p-r[i]));
  path.push([a,b]);}
 const whole=x.p.slice(1).map((p,i)=>p-x.p[i]);
 let w=whole;for(const [a,b] of path){w=w.slice(1).map((p,i)=>Math.abs(p-w[i]));if(a!==w[0]||b!==w.at(-1))throw Error("signed front");}
 return {packet:x,path};
}
console.log([2,3,4].map(d=>replay(find(20000000,d))));
