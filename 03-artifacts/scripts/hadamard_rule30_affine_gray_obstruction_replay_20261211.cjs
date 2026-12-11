const assert=require("node:assert/strict");
const width=128n,M=(1n<<width)-1n,wmax=16;
let x=1n,S=[x],p=[];
for(let t=1;t<=1<<wmax;t++){
 x=(x^(x<<1n|x<<2n))&M;S.push(x);
 if(!(t&(t-1))){const h=x^1n;p.push((h&-h).toString(2).length-1);}
}
function basis(weights,k){
 let v=Array(k).fill(0),sum=0,count=0;
 const order=Array.from({length:weights.length-1},(_,i)=>i+1).sort((a,b)=>weights[a]-weights[b]);
 for(const a of order){let b=a;while(b){const j=31-Math.clz32(b);if(v[j])b^=v[j];else{v[j]=b;sum+=weights[a];count++;break;}}if(count===k)break;}
 assert.equal(count,k);return sum;
}
let previous=0;
for(let k=1;k<=wmax;k++){
 const n=1<<k,w=S.slice(0,n).map(x=>p.slice(0,k).reduce((a,j,l)=>a|Number((x>>BigInt(j))&1n)<<l,0));
 const h=new Int32Array(n);
 for(let t=0;t<n;t++)h[w[t]^w[(t+1)%n]]++;
 assert(w.every((x,t)=>w[(t+n/2)%n]===(x^(n/2))));
 const edges=h.filter(x=>x>0).length;assert(edges>previous);previous=edges;
 if(k===4)assert.equal(h.flatMap?[...h.flatMap((x,i)=>x?[i]:[])].join(","):[...h].flatMap((x,i)=>x?[i]:[]).join(","),"1,5,7,9,13,15");
 for(let step=1;step<n;step*=2)for(let i=0;i<n;i+=2*step)for(let j=0;j<step;j++){
    const x=h[i+j],y=h[i+j+step];h[i+j]=x+y;h[i+j+step]=x-y;
 }
 const min=basis(h.map(x=>(n-x)/2),k);
 console.log([k,p[k-1],edges,min,min/n]);
}
