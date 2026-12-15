const B=1<<18,S=new Uint8Array(5e6),p=[];
for(let q=2;q<S.length&&p.length<B+3;q++)if(!S[q]){p.push(q);for(let j=q*q;j<S.length;j+=q)S[j]=1}
if(p.length!==B+3)throw Error("short prime list");
const a=new Uint8Array(B);
for(let j=0;j<B;j++)a[j]=((p[j+2]-p[j+1])/2)%2;
for(let b=1;b<B;b*=2)for(let j=0;j<B;j++)if(j&b)a[j]^=a[j^b];
const pop=n=>{let s=0;for(;n;n=Math.floor(n/2))s+=n&1;return s};
const out=[];
for(const n of [1,3,5,7,9,11]){
 const k=8*n-2*pop(n)+7, restored=[[],[]];
 for(let j=0;j+k+1<B;j++)if(a[j+k]===0&&a[j+k+1]===1){
   let good=true;for(let i=1;i<k;i++)if(!a[j+i]){good=false;break;}
   if(good)restored[1-a[j]].push(j);
 }
 out.push([n,k,restored.map(j=>j.length),restored.map(j=>j.slice(0,30))]);
}

if(JSON.stringify(out.map(v=>v[2]))!=='[[6,11],[0,0],[0,0],[0,0],[0,0],[0,0]]')throw Error('scan');console.log(JSON.stringify(out));
