const gc=(a,b)=>b?gc(b,a%b):a;
const verify=(ps)=>{
let D=2*ps.reduce((a,b)=>a*b,1), N=0, w=0, prod=0, joint=0, marg=ps.map(()=>0), c=new Map();
const leg=(a,p)=>{for(let i=1;i<p;i++)if(i*i%p===a%p)return 1;return -1};
for(let u=0;u<D;u++)if(gc(u,D)===1){
 const ch=ps.reduce((a,p)=>a*leg(u,p),1);
 for(let v=0;v<D;v++)if((v%2===0)===(ch===1)){
   const x=ps.map(p=>u%p===1?(v%p===0?p:0):1);N++; w+=ch*x.reduce((a,b)=>a*(b-1)**2,1);prod+=ch*x.reduce((a,b)=>a*b,1);if(ch===1&&x.every((z,i)=>z===ps[i]))joint++;
   x.forEach((z,i)=>{if(z===ps[i])marg[i]++});const k=[1+ch,...x].join(",");c.set(k,1+(c.get(k)||0));
 }
}
if(w!==N||prod!==0||joint/N!==marg.reduce((a,b)=>a*b/N,1))throw Error("joint or moment");
return {ps,N,w,prod,joint,marg,table:ps.length<=1?[...c]:undefined}
};
console.log([[5],[5,13],[5,13,17],[13,17]].map(verify));
