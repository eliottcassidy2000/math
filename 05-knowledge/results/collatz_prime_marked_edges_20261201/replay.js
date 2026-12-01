// Run with node replay.js.
const check=(c,m="assertion")=>{if(!c)throw Error(m)};
const N=200000,E=12,B=4*(3**3*N+100)+2;
const P=new Uint8Array(B+1);P.fill(1,2);
for(let d=2;d*d<=B;d++)if(P[d])for(let r=d*d;r<=B;r+=d)P[r]=0;
const p=(s,n)=>4*n-s, mark=(s,n)=>P[p(s,n)]===1;
const sign=[1,-1], mod=(x,m)=>(x%m+m)%m;
const first=s=>Array.from({length:24},(_,i)=>i+1).filter(n=>mark(s,n)).slice(0,10);
check(first(1).join()==="1,2,3,5,6,8,11,12,15,17");
check(first(-1).join()==="1,3,4,7,9,10,13,15,18,22");
function ret(n,s){let a=0,m=3*n+s;while(m%2===0){a++;m/=2;}return [m,a];}
const data=[];
for(const s of sign){
 let sources=0,odd=0,same=0,cross=0,ordinary=0,max={};
 let parity=[0,0];
 for(let n=1;n<=N;n++){
  if(mark(s,n)){
   sources++;
   if(n%2){
    odd++;
    const [m,a]=ret(n,s);
    parity[a%2]++;
    for(const t of sign){
     check(2**a*p(t,m)===3*p(s,n)+7*s-2**a*t);
     if(mark(t,m)){
      if(p(t,m)!==3)check(t===-s*(-1)**a);
      if(s===t)same++;else cross++;
      (max[t+":"+a]??=[]).push(n);
     }
    }
   }
   const n1=n%2?3*n+s:n/2;
   if(sign.some(t=>mark(t,n1)))ordinary++;
  }
  if(n>1&&mark(1,n)&&mark(-1,n))check(n%3===0);
 }
 data.push({s,sources,odd,same,cross,parity,ordinary});
}
for(let S=1;S<=E;S++)for(let a=1;a<S;a++)for(const s of sign)for(const t of sign){
 const b=S-a,V=2**(1+S);
 let hit=0;
 for(let n=1;n<V;n+=2){const [x,d]=ret(n,s);if(d===a&&ret(x,t)[1]===b)hit++;}
 check(hit===1);
}
function order2(m){let d=1,u=2;while(u!==1){u=u*2%m;d++;}return d;}
check(order2(19)===18&&order2(27)===18&&3*9%27===0);
console.log({N,plus:first(1),minus:first(-1),data});
