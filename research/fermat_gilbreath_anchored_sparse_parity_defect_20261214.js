'use strict';
const max=Number(process.argv[2]||100000000), boundary=6;
const M=new Uint8Array((max>>1)+1);
for(let p=3;p*p<=max;p+=2)if(!M[p>>1])for(let j=p*p;j<=max;j+=2*p)M[j>>1]=1;
let n=0;for(let p=5;p<=max;p+=2)if(!M[p>>1])n++;
const raw=new Uint8Array(n), end=new Uint32Array(n);
let i=0,prev=3;
for(let p=5;p<=max;p+=2)if(!M[p>>1]){raw[i]=((p-prev)>>1)&1;end[i++]=p;prev=p;}
const hits=Array.from({length:boundary+1},()=>[]),ds=new Int32Array(boundary);
let checks=0;
outer:for(let m=1;m<=n;m++){
 let k=0;
 for(let j=0;j<m;j++){
  checks++;let v=raw[j]^raw[m-1-j];
  for(let a=0;a<k;a++)v^=Number((j&ds[a])===ds[a]);
  if(v){if(k===boundary)continue outer;ds[k++]=j;}
 }
 hits[k].push([m,end[m-1],Array.from(ds.slice(0,k)),end[m-1]-(end[m-2]??3)===2]);
}
const border=new Int32Array(n);
for(let i=1;i<n;i++){let j=border[i-1];while(j&&raw[i]!==raw[j])j=border[j-1];border[i]=j+Number(raw[i]===raw[j]);}
if(max===100000000){
 if(JSON.stringify(hits.map(x=>x.length))!==JSON.stringify([3,0,2,1,4,3,3])||checks!==81349699||border[n-1]!==4)throw Error('census');
}
console.log(JSON.stringify({max,n,checks,hits,longestBorder:border[n-1],leastPeriod:n-border[n-1]},null,2));