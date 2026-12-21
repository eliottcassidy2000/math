// Exact hybrid matching / min-plus test for the first 1,048,576 actual prefixes.
const N=1<<20,limit=17000000,sieve=new Uint8Array(limit+1),p=[];
for(let i=2;i*i<=limit;i++)if(!sieve[i])for(let j=i*i;j<=limit;j+=i)sieve[j]=1;
for(let i=3;i<=limit&&p.length<N+2;i+=2)if(!sieve[i])p.push(i);
const a=p.slice(1).map((x,i)=>(x-p[i])/2);
function tau(d,w){
 let F=new Int32Array(2),S=0;F[1]=1;
 let out=new Int32Array(w+2),n=1;
 for(let i=w-1;i>=0;i--){
  let z=d[i],S2=S+z,G=new Int32Array(S2+2),min=Infinity;
  for(let x=0;x<=S2+1;x++){
   let y=Math.abs(x-z),f=y<=S+1?F[y]:F[S+1]+n*(y-S-1),v=x+f;
   G[x]=v;if(v<min)min=v;
  }
  out[i]=min;F=G;S=S2;n++;
 }
 return out;
}
function run(W){
 let e=new Int32Array(W),m=new Int32Array(W+2),dp=0,fail=0,gfail=0,ofail=0,first=[];
 for(let j=0;j<N;j++){
  let y=a[j],h=0,width=Math.min(W,j+1);
  for(let i=0;i<width;i++){let old=e[i];e[i]=y;if(y>1)h=i+1;y=Math.abs(y-old);}
  if(h===width)throw Error("front/bottom not binary");
  m[width]=m[width+1]=0;
  for(let i=width-1;i>=0;i--)m[i]=Math.max(m[i+1],e[i]+m[i+2]);
  let bad=[];
  for(let i=0;i<h;i++)if(e[i]>1&&e[i]>1+m[i+2]&&j!==7)bad.push([i+2,e[i]-1]);
  let z=a[j+2]??0;if(z>1+m[0])bad.push([0,z-1]);
  if(bad.length){
   dp++;let t=tau(e,width),b=bad.filter(([i,q])=>t[i]<q);
   if(b.length){fail++;for(let [i,q] of b){if(i===0)gfail++;else ofail++;}
    if(first.length<10)first.push({j:j+1,b:b.map(([i,q])=>({i,q,t:t[i],m:m[i]}))});}
  }
 }
 return {W,dp,fail,gfail,ofail,first};
}
const a163=run(163),a162=run(162);
console.log(a163,a162);
if(a163.dp!==15||a163.fail!==0||a162.dp!==15||a162.fail!==1||a162.first[0].j!==523606)throw Error("certificate mismatch");
