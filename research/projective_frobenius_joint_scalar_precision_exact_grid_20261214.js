for(const [q,p,D] of [[2,2,8],[3,3,3],[4,2,4],[5,5,5],[8,2,4],[9,3,3],[16,2,4]]){
 const M=q**D-q, log=j=>{let h=1,s=0;while(h<j){h*=p;s++;}return s;};
 for(let c=1;c<q;c++)if((q-1)%c===0)for(let k=1;k<=D;k++){
  let stock=1n;
  for(let j=2;j<=D;j++){
   const W=c*q**Math.max(0,j-k)*p**log(Math.min(j,k)), A=(q-1)*q**(j-1)/W;
   if(!Number.isInteger(A))throw Error("atom integrality");
   for(let a=0;a<A;a++)stock|=stock<<BigInt(W);
  }
  let expected=0n;const h=c*(k===1?q:p),cap=k===1?(q-1)/c:q*(q-1)/(p*c);
  for(let s=0;s<=M;s+=h){
   let good=true;if(k<=2&&cap<q-1)for(let v=s/h;v>0;v=Math.floor(v/q))if(v%q>cap){good=false;break;}
   if(good)expected|=1n<<BigInt(s);
  }
  if(expected!==stock)throw Error("size support q,p,D,c,k="+[q,p,D,c,k]);
 }
}
console.log("All scalar subgroups and precisions verified in seven finite towers.");
