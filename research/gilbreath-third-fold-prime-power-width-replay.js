function make(p,k){
 const vals=(k)=>p===2?[...Array(Math.floor(k/2)).fill(2),...(k%2?[1]:[])]:Array(k).fill(1);
 const left=vals(k),right=vals(k);if(p===2&&k>=3&&k%2)right.reverse();
 const P=BigInt(p),power=(j)=>P**BigInt(j);
 const weights=e=>e.map(x=>Number(power(x)));
 const mags=e=>e.map((_,i)=>power(e.slice(i+1).reduce((a,b)=>a+b,0)));
 const L=weights(left),R=weights(right),u=mags(left),v=mags(right);
 let z=[],x=[0n],rows=[];
 function add(l,r,sign){for(let i=0;i<l;i++){z.push(r);x.push(x.at(-1)+BigInt(sign)*r);}}
 function row(ln,lv,rn,rv,plateau=false){
  rows.push([BigInt(ln),BigInt(rn)]);add(ln,lv,1);if(plateau)add(1,0n,0);add(rn,rv,-1);
  if(x.at(-1)!==0n)throw Error("nonzero boundary");
 }
 for(let j=L.length-1;j>=1;j--)row(L[j],u[j],1,u[j-1]);
 row(L[0],u[0],R[0],v[0],u[0]===v[0]);
 for(let j=1;j<R.length;j++)row(1,v[j-1],R[j],v[j]);
 const h=[1n];for(let t of x)h.push(h.at(-1)+t);
 const dif=(a)=>a.slice(1).map((b,i)=>b>=a[i]?b-a[i]:a[i]-b);
 if(dif(h).join()!==x.join()||dif(x).join()!==z.join())throw Error('lift');
 const gos=(a,b)=>b?gos(b,a%b):a;
 let G=0n;
 for(let omission=0;omission<=rows.length;omission++){
  let D=1n;for(let i=0;i<rows.length;i++)D*=rows[i][+(i>=omission)];G=gos(G,D);
 }
 if(G!==power(k))throw Error('determinantal divisor');
 if(rows.slice(0,L.length-1).some(r=>r[1]!==1n)||rows.slice(L.length).some(r=>r[0]!==1n))throw Error('unit matching');
 const goal=p===2?(k===1?7:5*k+1):2*k*(p+1)+1;
 if(h.length!==goal)throw Error([p,k,h.length,goal]);
 return {width:h.length,firstFold:x.map(String),h:h.map(String)};
}
for(let p of [2,3,5,7,11,13,17])for(let k=1;k<=15;k++)make(p,k);
console.log({examples:[1,2,3,4,5].map(k=>[k,make(2,k).width]),p2k3:make(2,3)});