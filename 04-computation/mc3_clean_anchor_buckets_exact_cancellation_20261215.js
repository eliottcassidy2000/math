const gcd=(a,b)=>b?gcd(b,a%b):a;
const plus=(m,n,c)=>{m.set(n,(m.get(n)||0)+c);if(!m.get(n))m.delete(n)};
const mult=(a,b)=>{let out=new Map;for(const [i,u] of a)for(const [j,v] of b){const d=gcd(i,j);plus(out,i*j/d,d*u*v)}return out};
const ret=(r,x)=>{let y=new Map;for(const [s,u] of x){const d=gcd(r,s);plus(y,s/d,d*u)}return y};
const C=(p)=>new Map([[1,p],[p,-1]]);
const mix=(p,q)=>{let u=1;while((u*p-1)%q)u++;let v=(1-u*p)/q;return new Map([[1,1],[p,-u],[q,-v]])};
let kernel=0,minima=0;
for(const [a,p,q] of [[9,5,7],[25,3,11],[27,5,13],[49,3,5]]){
 const K=mult(C(p),mix(p,q));
 for(const b of [p*p,p*q]){if(ret(b,K).size)throw Error("kernel");kernel++;}
 for(const j of [1,2,4,8,9,10,13])if(gcd(j,p*q)===1){
  const l=new Map([[j,a],[a*j,-1]]);if(gcd(a,j)!==1)continue;
  const x=mult(l,K);
  if(ret(a,x).size||ret(p*p,x).size||ret(p*q,x).size)throw Error("repair");
  for(const [d,v] of l)if(x.get(d)!==p*v)throw Error("clean output");
  kernel++;
 }
}
for(const p of [3,5,7,11,13])for(const P of [1,5,7,13,17,35,77,143])if(gcd(p,P)===1){
 const b=(p-1)/2,m=p*P, x=(m-1)/2,y=(1-P)/2;
 if(x+p*y!==b||p*Math.max(0,-y)!==p*(P-1)/2)throw Error("attainment");
 const ans=Math.min(...Array.from({length:15},(_,j)=>x+m*(j-7)).map(t=>Math.max(0,-t)+Math.max(0,t-b)));
 if(ans!==p*(P-1)/2)throw Error("sharp");
 minima++;
}

console.log({kernel,minima});
