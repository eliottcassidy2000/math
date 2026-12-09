// node replay.js

const assert=(a,s)=>{if(!a)throw Error(s);};
const add=(d,k,v)=>d.set(k,(d.get(k)||0)+v);
const R=m=>new Map(Array.from({length:m},(_,i)=>[2*i-m+1,1]));
const cmp=(p,q)=>{
 const L=p+q,r=p-q, G=new Map(R(r)), M=new Map();
 for(const [k,u] of R(p))for(const [l,v] of R(q)){add(G,k+l+1,-u*v);add(G,k+l-1,u*v);}
 let zer=0,one=0,two=0;
 for(let j=0;j<L;j++){const k=2*j-L+1,v=j<p?1:-1;M.set(k,v);zer+=v;one+=k*v;two+=k*k*v;}
 for(const k of new Set([...G.keys(),...M.keys()]))assert((G.get(k)||0)===(M.get(k)||0),'Laurent frame');
 assert(zer===r&&one===-2*p*q&&3*two===r*(r*r-1),'moments');
 const D=r*r*(r*r-1)/12;
 let sum=0,lin=0;for(let i=1;i<r;i++){sum+=(r-i)*i*i;lin+=(r-i)*i;}
 assert(sum===D&&D===r*lin/2,'Gram area');
};
for(let p=2;p<=35;p++)for(let q=1;q<p;q++)cmp(p,q);
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(const [r,P,V,d,w,K,W,U] of [[9,136,134,15,6,68,3,67],[26,507,468,1,195,13,5,12],[26,1275,1260,1,195,85,13,84],[288,496225,495647,861,816,496225,816,495647]]){
 const D=r*r*(r*r-1)/12;
 assert(P*P-V*V===D&&d*w*w===D&&gcd(P,w)===gcd(V,w),'norm');
 assert(K*K===U*U+d*W*W&&gcd(U,W)===1,'primitive norm');
}
const prime=x=>x>=2&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).every(k=>x%k);
const den=m=>Array.from({length:m+1},(_,i)=>i+1).filter(p=>prime(p)&&m%(p-1)===0).reduce((x,y)=>x*y,1);
assert([6,12,24,48].map(den).join()==='42,2730,2730,46410','Bernoulli denominators');
function powerUnit(f,x,y,M){
 function mul(A,B){return[A[0]*B[0]+f*A[1]*B[1],A[0]*B[1]+A[1]*B[0]];}
 let r=[1n,0n],j=0;
 do{r=mul(r,[x,y]);j++;}while((r[0]-1n)%M!==0n||r[1]%M!==0n);
 assert(r[0]*r[0]-f*r[1]*r[1]===1n,'norm-one transport');
 return [r,j];
}
for(const [d,f,x,y] of [[1n,3n,2n,1n],[2n,6n,5n,2n],[6n,2n,3n,2n],[15n,5n,9n,4n],[69n,23n,24n,5n]]){
 assert(((d%3n)?3n*d:d/3n)===f,'class involution');
 const [[r,s],j]=powerUnit(f,x,y,24n);
 assert(3n*(r*r-1n)/d===(d%3n?9n:1n)*s*s,'squareclass retained');
 assert(r%24n===1n&&s%24n===0n,'matched residue');
}
console.log('Signed characters, Gram identities, primitive split examples, and common-residue Pell rails pass.');

