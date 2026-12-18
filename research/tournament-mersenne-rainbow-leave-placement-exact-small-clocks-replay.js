function check(m,order){
 const n=(1<<m)-1,k=(n-1)/3,d=Array.from({length:m},(_,i)=>1<<i),holes=[],E=Array.from({length:m},()=>new Int32Array(n).fill(1));let s=0;
 for(let i of order){E[i][s]=0;holes[i]=s;s=(s+d[i])%n;}if(s!==0)throw Error();
 function prev(F,i){let j=(i+m-1)%m;return E[i].map((_,s)=>{let x=(s+n-d[j])%n;return E[i][x]-F[x]-F[(x+d[i])%n]})}
 let F=new Int32Array(n);for(let z=0;z<m;z++)F=prev(F,(m-z)%m);
 if(F.some(x=>x!==k&&x!==k+2))return null;F=F.map(x=>(x-k)/2);
 const T=[F];
 for(let z=0;z<m-1;z++){F=prev(F,(m-z)%m);if(F.some(x=>x!==0&&x!==1))return null;T.push(F);}
 if(F.reduce((s,x)=>s+x,0)!==k)throw Error();
 return T.reverse().map((f,i)=>Array.from(f).flatMap((x,j)=>x?[j]:[]));
}
for(const [m,want] of [[3,2],[5,24],[7,720],[9,40320]]){
 let found=0;
 function visit(t){
  if(t.length===m){if(check(m,t))found++;return;}
  for(let i=1;i<m;i++)if(!t.includes(i))visit([...t,i]);
 }
 visit([0]);if(found!==want)throw Error(m+" "+found);
 console.log(m,found);
}
