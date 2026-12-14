const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
let tested=0,positive=0,scalar=0,sample={};
for(let p=5;p<=211;p++) if(prime(p)){
 const m=x=>(x%p+p)%p, sq=Array.from({length:p},()=>[]);
 for(let y=0;y<p;y++)sq[m(y*y)].push(y);
 const inv=x=>{for(let i=1;i<p;i++)if(m(i*x)===1)return i;throw Error('zero');};
 const add=(A,B)=>{
   if(!A)return B;if(!B)return A;
   const [a,b]=A,[c,d]=B;
   if(a===c&&m(b+d)===0)return null;
   const l=a===c?m(3*a*a*inv(m(2*b))):m((d-b)*inv(m(c-a)));
   const x=m(l*l-a-c); return [x,m(l*(a-x)-b)];
 };
 const mul=(n,P)=>{let Q=null;while(n){if(n%2)Q=add(Q,P);P=add(P,P);n=Math.floor(n/2);}return Q;};
 const image=new Map();
 for(let x=1;x<p;x++){
  const z=m((x**3+4)*inv(m(x*x))), factor=m((x**3-8)*inv(m(x**3)));
  for(const y of sq[m(x**3+1)]){
   const yy=m(y*factor),key=z+':'+yy;
   if(m(yy*yy-z**3+27)!==0) throw Error('curve');
   image.set(key,(image.get(key)||0)+1);
  }
 }
 for(let k=1;k<p;k++){
  const d=m(-27*m(k*k)**2+9*k*k-1);
  if(!d) continue;
  let roots=0;
  for(let x=0;x<p;x++)if(m(x**3-x*x+3*k*k*x-k*k)===0)roots++;
  let vals=[];
  for(const s of sq[d]){
   const key=m(3-27*k*k)+':'+m(-27*k*s);
   let c=image.get(key)||0; positive++; vals.push(c);
   if(p%3===2){
    scalar++;
    if((mul((p+1)/3,[m(3-27*k*k),m(-27*k*s)])===null)!==(roots===3))throw Error('scalar');
   }
   if(c!==(roots===3?3:0))throw Error([p,k,s,c,roots]);
  }
  if((roots===1)!==(vals.length===0))throw Error('sign');
  tested++;
  if(p===23)(sample[roots]??=[]).push(k);
 }
}
console.log({tested,positive,scalar,sample});
