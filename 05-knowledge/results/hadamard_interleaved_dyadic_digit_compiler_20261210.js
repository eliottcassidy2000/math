
const C=[5n,10n,64n,64n],F=[11n,22n,200n,200n],v=[9n,80n];
const mv=([a,b,c,d],[x,y],q)=>[(a*x+b*y)%q,(c*x+d*y)%q];
const tr=(t,z,q)=>mv([1n,2n,2n**BigInt(t+1),2n**BigInt(t+1)],z,q);
function dyadic(r,a,m=1n){
 const q=(1n<<BigInt(a))*m;
 let z=[v,mv(C,v,q),mv(F,v,q),mv(C,mv(F,v,q),q)].find(s=>s[0]%8n===r%8n);
 if(!z)throw "low address";
 z=[z[0],8n*z[1]%q];
 for(let i=3;i<a;i++){
  const k=1n<<BigInt(i);if(z[1]%k)throw "reservoir";
  const options=[i-2,i-1].map(t=>tr(i,tr(t,z,q),q));
  if((options[0][0]-options[1][0])%(2n*k)===0n)throw "equal bit";
  z=options.find(s=>s[0]%(2n*k)===r%(2n*k));if(!z)throw "no bit";
 }
 return z;
}
const gcd=(x,y)=>y?gcd(y,x%y):x;
let cnt=0;
for(let a=3;a<=13;a++)for(let r=1n;r<2n**BigInt(a);r+=2n){
 const M=3n*5n*7n*11n*13n,[D,U]=dyadic(r,a,M);
 if(D%(1n<<BigInt(a))!==r||U%(1n<<BigInt(a))||gcd(gcd(D,U),M)!==1n)throw [a,r];
 cnt++;
}
console.log(cnt);
