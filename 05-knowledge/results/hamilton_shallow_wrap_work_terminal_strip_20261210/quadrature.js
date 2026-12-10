function moments(c,N=15000){
 const a=1/(2*c*c),b=2*a/(1+Math.sqrt(1-4*a));
 return [0,1,2,3].map(j=>{
  let sum=0;
  for(let i=0;i<N;i++){
   const t=(i+.5)/N;
   const theta1=a*t,theta2=a+(b-a)*t;
   const V1=theta1*(1-theta1)/a,V2=theta2*(1-theta2)/a;
   sum+=a*2*a/(1-theta1)*V1**j+(b-a)*(2*a/(theta2*(1-theta2))-2)*V2**j;
  }
  return sum/N;
 });
}
for(const c of [2,4,8,16,32,64]){
 const [z,a,b,d]=moments(c);
 console.log(c,c**4*(a/z-.5),c*c*(b/z-1/3),c*c*(d/z-.25));
}