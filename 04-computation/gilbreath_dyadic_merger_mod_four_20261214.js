const assert=require('node:assert/strict');
const tick=a=>a.slice(1).map((x,j)=>Math.abs(x-a[j]));
function read(b){
 const k=b.length;
 let bit=(b[0]+b[(k-1)/2])&1,l=0,r=0,a=b.slice(),pins=0;
 for(let u=1;a.length;u++,a=tick(a)){
   l+=a[0];r+=a.at(-1);
   for(let j=0;j<a.length-1;j++)if(((j+1)&(k-u+1))===j+1){
     pins++;if(a[j]<a[j+1]&&((a[j]+a[j+1])&1))bit^=1;
   }
 }
 assert.equal((l-r)&1,0);
 assert.equal(bit,((l-r)/2)&1);
 assert.equal(pins,3**Math.log2(k+1)-2*(k+1)+1);
 return {l,r,bit,pins};
}
let checks=0;
for(const k of [3,7,15,31,63,127])for(let t=0;t<400;t++){read(Array.from({length:k},(_,i)=>((t+1)*(i+3)**2+Math.floor(Math.sin(t*i+3)*27+27))%31));checks++;}
const N=3100000,s=new Uint8Array(N+1),ps=[];
for(let p=2;p<=N;p++)if(!s[p]){
 ps.push(p);if(p*p<=N)for(let q=p*p;q<=N;q+=p)s[q]=1;
}
for(const [first,expectL,expectR,expect] of [[571811,8,4,2],[929029,10,4,8]]){
 const q=ps.slice(ps.indexOf(first),ps.indexOf(first)+10),g=q.slice(1).map((p,i)=>(p-q[i])/2),b=g.slice(1,-1),A=g[0],B=g.at(-1);
 const {l,r,bit}=read(b);assert.equal(l,expectL);assert.equal(r,expectR);
 assert.equal(q[1]%105,11);assert.equal(b.map(x=>x&1).join(''),'1101010');
 assert.equal(((A-B)%4+4)%4,2);assert(A>=l&&B>=r);
 let a=g;while(a.length>1)a=tick(a);
 assert.equal(a[0],expect);assert.equal(a[0],Math.abs(A-B-l+r));
 console.log({q,A,B,l,r,bit,merge:a[0]});
}
console.log({checks});

for(const [first,expectedL,expectedR,expectedApex] of [[221173,5,5,6],[3041893,7,5,4]]){
 const q=ps.slice(ps.indexOf(first),ps.indexOf(first)+10),g=q.slice(1).map((p,i)=>(p-q[i])/2),b=g.slice(1,-1);
 const z=read(b);assert.equal(q[1]%105,67);assert.equal(b.map(x=>x&1).join(''),'0111011');
 assert.equal(g[0],12);assert.equal(g.at(-1),6);assert.equal(z.l,expectedL);assert.equal(z.r,expectedR);
 let a=g;while(a.length>1)a=tick(a);assert.equal(a[0],expectedApex);console.log({q,g,z,apex:a[0]});
}
