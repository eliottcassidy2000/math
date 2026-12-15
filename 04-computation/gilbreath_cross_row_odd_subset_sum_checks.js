function report(x){console.log(x)}
let cert=0;
for(let H=4;H<=13;H++){
 let seen=new Set();
 for(let d=0;d<H;d++){
   for(let bits=1;bits<1<<(H-d);bits++){
     let n=bits, s=0;while(n){s^=1;n&=n-1;}if(!s)continue;
     let val=bits;for(let j=0;j<d;j++)val^=val<<1;
     if(seen.has(val))throw Error("cross-row collision of odd marks");
     seen.add(val);cert++;
   }
 }
}
const N=200000, composite=new Uint8Array(N+1), primes=[];
for(let j=2;j<=N;j++)if(!composite[j]){primes.push(j);if(j*j<=N)for(let k=j*j;k<=N;k+=j)composite[k]=1;}
function rowLabels(a){const x=[];for(let i=0;i<a.length;i++){x.push([a[i],[i]]);for(let j=i+1;j<a.length;j++)for(let k=j+1;k<a.length;k++)x.push([a[i]+a[j]+a[k],[i,j,k]]);}return x;}
outer:for(let p=1;p+6<primes.length;p++){
 const ps=primes.slice(p,p+7), gaps=ps.slice(1).map((x,j)=>(x-ps[j])/2);
 const tri=[gaps];for(let d=0;d<2;d++)tri.push(tri[d].slice(1).map((x,j)=>Math.abs(x-tri[d][j])));
 const maps=tri.map(rowLabels);
 if(tri.some(row=>row.includes(0))||maps.some(m=>new Set(m.map(x=>x[0])).size!==m.length))continue;
 for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)for(const [v,I] of maps[i])for(const [w,J] of maps[j])if(v===w&&I.length===3&&J.length===3){report({cert,ps,tri,match:[i,I,j,J,v]});break outer;}
}
