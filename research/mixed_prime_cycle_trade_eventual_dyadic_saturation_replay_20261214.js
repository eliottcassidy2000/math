const primes=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71];
const choose=n=>primes.slice(0,n);
function star(P){
 const t=P.length, H=2**(t-1), sum=P.reduce((a,b)=>a+b,0), c=t%2?P[1]+1:1;
 const F=t%2?(t+1)*c+(t-1)*(c-P[0])+t-2:t+1;
 return (sum-c)*H+F;
}
let cases=0, tables=[];
for(let t=2;t<=10;t++){
 const B=choose(t), H=2**(t-1), b=primes.filter(p=>p!==2&&!B.includes(p)).slice(0,t-1).reverse();
 const generators=b.map((a,i)=>a*star(B.slice(0,i+2))*2**(t-2-i));
 let rows=[0];for(const g of generators)rows=rows.concat(rows.map(x=>x+g));
 const mod=new Set(rows.map(n=>n%H)), T=Math.max(...rows)-H+1;
 if(mod.size!==H)throw Error(t);
 for(let A=T;A<T+3*H;A++){
  const r=rows.find(x=>x%H===A%H);
  if(r===undefined||r>A||(A-r)%H!==0)throw Error([t,A,r]);cases++;
 }
 tables.push([t,H,b,T/H]);
}
console.log({cases,tables});
