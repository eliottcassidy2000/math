function replay(limit=1000000,e=64,d=80){
const z=new Uint8Array(limit+1),p=[];for(let i=2;i<=limit;i++){if(z[i])continue;if(i>=3)p.push(i);if(i*i<=limit)for(let j=i*i;j<=limit;j+=i)z[j]=1;}
const n=p.length-1, H=[Uint8Array.from(p.slice(1),(x,i)=>(x-p[i])/2)];
for(let j=0;j<d;j++){let a=H[j],b=new Uint8Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i]-a[i+1]);H.push(b)}
const U=[H[e].map(x=>x>6?x:6-(x&1))];for(let j=e;j<d;j++){let a=H[j],v=U.at(-1),b=new Uint8Array(v.length-1);for(let i=0;i<b.length;i++)b[i]=Math.max(v[i]-(a[i+1]&1),v[i+1]-(a[i]&1));U.push(b)}
const res=[]; if(U.at(-1).filter(x=>x>6).length!==43) throw Error('active outputs'); if(Math.max(...H[80])!==6 || Math.max(...H[79])!==7) throw Error('entry');
for(let r=d-6;r<d;r++){
 const v=U[r-e],h=H[r],w=d-r+1,N=1<<w, mask=N/2-1;
 let dp=new Int32Array(N/2).fill(1000000);dp[0]=0;
 let backs=[],danger=0,assignments=0,worst=0;
 for(let k=0;k<v.length;k++){
   let i=k-w+1, bans=[];
   if(i>=0&&U.at(-1)[i]>6){
     danger++;
     const hit=new Uint8Array(N);
     const x=new Uint8Array(w);
     function visit(j,m){
       if(j===w){
          assignments++;
          const y=x.slice();
          for(let a=w-1;a>0;a--)for(let b=0;b<a;b++)y[b]=Math.abs(y[b]-y[b+1]);
          if(y[0]>6)hit[m]=1;
          return;
       }
       for(let z=h[i+j]&1;z<=v[i+j];z+=2){x[j]=z;visit(j+1,m|(z!==h[i+j]?1<<(w-1-j):0));}
     }
     visit(0,0);
     for(let b=0;b<N;b++)if(hit[b])bans.push(b);
     worst=Math.max(worst,bans.length)
   }
   const nd=new Int32Array(N/2).fill(1000000), parent=new Int8Array(N/2).fill(-1);
   for(let a=0;a<=mask;a++)if(dp[a]<1000000)for(let b=0;b<2;b++){
     const m=2*a+b, t=m&mask;
     if(bans.some(q=>(q&m)===0))continue;
     if(dp[a]+b<nd[t]){nd[t]=dp[a]+b;parent[t]=a;}
   }
   dp=nd;backs.push(parent);
 }
 let t=dp.indexOf(Math.min(...dp)),select=[];
 for(let k=v.length-1;k>=0;k--){if(t&1)select.push(k);t=backs[k][t]}
 res.push({r,w,danger,assignments,worst,reads:select.length,starts:select.reverse().map(i=>[p[i],h[i]])});
}
return res;}
const results=replay();
const want=[17,20,29,32,34,38];
if(JSON.stringify(results.map(x=>x.reads))!==JSON.stringify(want)) throw Error("unexpected optimum");
console.log(JSON.stringify(results,null,2));
