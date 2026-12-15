function scan(N,W){
const mark=new Uint8Array(N>>1);
for(let p=3;p*p<N;p+=2)if(!mark[p>>1])for(let j=p*p;j<N;j+=2*p)mark[j>>1]=1;
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const groups=new Map();let p=[],w=[],count=0;
for(let n=3;n<N;n+=2)if(!mark[n>>1]){
 if(p.length)w.push((n-p.at(-1))/2);p.push(n);
 if(w.length>W){w.shift();p.shift();}if(w.length<W)continue;
 let lo=Math.min(...w),hi=Math.max(...w);if(hi-lo<2||hi-lo>3)continue;
 if((w[0]^w[1]^w[2]^w[3])&1)continue;
 if(w.some((x,i)=>i>=4&&((x^w[i-4])&1)))continue;
 if(w.some((x,i)=>i+3<W&&((a)=>Math.max(...a)-Math.min(...a)<2||a.reduce((g,x)=>gcd(g,x-a[0]),0)!==1)(w.slice(i,i+4))))continue;
 let y=w.slice();for(let t=0;t<3;t++)y=y.slice(1).map((v,i)=>Math.abs(v-y[i]));
 const signature=w.slice(0,4).map(x=>x&1).join(""),key=y.map(x=>x/2).join("");
 if(y.some(x=>x!==0&&x!==2))throw Error("cap");
 const b=groups.get(signature)||new Map();if(!b.has(key))b.set(key,{p:p.slice(),w:w.slice(),y});groups.set(signature,b);count++;
}
return {N,W,count,groups:[...groups].map(([k,m])=>[k,m.size,[...m].slice(0,20)])};
}
const r=scan(Number(process.argv[2]||100000000),8);
if(r.N===100000000 && (r.count!==38 || r.groups.find(g=>g[0]==="1001")[1]!==3))throw Error(JSON.stringify(r));
console.log(JSON.stringify(r,null,2));