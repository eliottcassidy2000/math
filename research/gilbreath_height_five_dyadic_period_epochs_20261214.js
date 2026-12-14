function certify(M=500000000){
 const n=M>>>1, bits=new Uint8Array((n+8)>>>3), a=[];
 let pprev=0,gprev=0, N=0,run=0,L=0,at=0;
 for(let i=1;i<n;i++)if(!(bits[i>>>3]>>(i&7)&1)){
  const p=2*i+1;
  if(p*p<=M){for(let j=(p*p-1)>>>1;j<n;j+=p)bits[j>>>3]|=1<<(j&7);}
  if(pprev){
   const g=(p-pprev)/2;
   if(a.length<4096)a.push(g);
   N++;
   if(gprev&&Math.abs(g-gprev)%3===1){run++;if(run>L){L=run;at=p;}}else run=0;
   gprev=g;
  }
  pprev=p;
 }
 let P=1;while(P<L+1)P*=2;if(P>=a.length)throw Error("store more early gaps");
 const periods=[];
 for(let q=1;q<=P;q*=2){let j=0;while(j+q<a.length&&(a[j]&1)===(a[j+q]&1))j++;if(j+q===a.length)throw Error("need longer initial prefix");periods.push([q,j,q+j]);}
 const cutoff=Math.max(...periods.map(x=>x[2]));
 let R=a.slice(0,cutoff),wall=[];while(R.length){wall.push(R[0]);R=R.slice(1).map((v,i)=>Math.abs(v-R[i]));}
 if(wall.some(x=>x>1))throw Error("early wall");
 return {M,N,last:pprev,L,at,cap:L+1,P,cutoff,periods};
}
const r=certify();
if(r.N!==26355865||r.last!==499999993||r.L!==20||r.cutoff!==34)throw Error("certificate mismatch");
console.log(r);