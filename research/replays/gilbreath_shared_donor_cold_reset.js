const N=17610;
const composite=new Uint8Array(N);
for(let p=2;p*p<N;p++)if(!composite[p])
  for(let m=p*p;m<N;m+=p)composite[m]=1;
const P=[];for(let i=2;i<N;i++)if(!composite[i])P.push(i);
const fold=(a,t)=>{for(let i=0;i<t;i++)a=a.slice(1).map((v,j)=>Math.abs(v-a[j]));return a;};
const check=(a,b)=>{if(a.join()!==b.join())throw Error(a+' != '+b);};
for(const [lower,z] of [[2963,14],[17573,8]]){
  const i=P.indexOf(lower),p=P.slice(i,i+6),g=p.slice(1).map((v,j)=>(v-p[j])/2);
  check(g,[3,1,z,1,5]);const y=fold(g,2);check(y,[z-3,0,z-5]);check(fold(y,2),[2]);
  console.log({p,g,y});
}
check(fold([11,0,3],2),[8]);check(fold([5,0,9],2),[4]);
for(const d of [2,4,8,16,32,64,128,256])for(const A of [2,8,14,20]){
  const x=Array(2*d+1).fill(1);x[d]+=A;
  const y=Array(d+1).fill(0);y[0]=y[d]=A;
  check(fold(x,d),y);check(fold(y,d),[0]);
}
console.log("verified two prime windows and 32 dyadic resets");
