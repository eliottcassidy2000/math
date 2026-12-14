
function go(N){
 const P=[], c=new Uint8Array(200000);for(let i=2;i<c.length;i++)if(!c[i]){P.push(i);for(let j=i*i;j<c.length;j+=i)c[j]=1;}
 function isp(z){if(z<c.length)return z>1&&!c[z];for(let i=0;P[i]*P[i]<=z;i++)if(z%P[i]===0)return false;return z>1;}
 const y=[P.slice(0,N+2).slice(1).map((p,i)=>p-P[i])];
 for(let t=0;t<N;t++){const a=y[t],b=new Uint16Array(N-t);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i+1]-a[i]);y.push(b);}
 let results=[];
 for(const H of [8]){
  let counts={n:N,H,open:0,finite:0,finiteStarts:0,compatible:0,primeMatches:0,lift:0,primeLifts:0,rayLifts:0};
  let examples=[],open=[],big=[];
  const A=new Uint16Array(N),Z=new Uint16Array(N);
  for(let n=2;n<=N;n++){
   let x=y[0][n],u=x,sum=0,cap=0,first=-1;
   for(let t=0;t<n;t++){const a=A[t]=y[t][n-1-t];sum+=a;const v=Z[t]=Math.abs(u-a);if(!cap&&u<a&&(v&(H/2-1))){cap=sum-(v&(H-1));first=t;}u=v;}
   if(cap){counts.finite++;if(cap>=x+2*H)counts.finiteStarts++;}
   else {counts.open++;const flip=((x-sum-u)&H)!==0;counts.rayLifts+=+flip;open.push([n,x,sum,flip]);}
   let ran=0;
   for(let v=x+2*H;v<=(cap||sum-1);v+=2*H){
    let q=v,t=0;
    for(;t<n;t++){q=Math.abs(q-A[t]);if((q^Z[t])&(H-1))break;}
    if(t!==n)continue;
    const prime=isp(P[n]+v);
    if(q!==u)throw Error(JSON.stringify({n,x,v,q,u})); counts.compatible++;counts.primeMatches+=+prime;
    if((q^u)&H){counts.lift++;counts.primeLifts+=+prime;if(examples.length<10)examples.push({n,prime,earlier:P[n],actual:P[n+1],alt:P[n]+v,old:u,apex:q,cap,first,sum});}
    ran++;
   }
   if(ran&&big.length<10)big.push([n,ran,cap,first]);
  }
  results.push({counts,examples,open,big});
 }
 return results;
}
console.log(go(8192));
