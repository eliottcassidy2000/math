function mod(x,n){return (x%n+n)%n}
function pow(x,e,n){let a=mod(x,n), t=1n;for(;e;e>>=1n,a=a*a%n)if(e&1n)t=t*a%n;return t}
function dot(a,b){return a[0]*b[0]+a[1]*b[1]}
function det(a,b){return a[0]*b[1]-a[1]*b[0]}
function abs(x){return x<0n?-x:x}
function shortest(D,c){
 let a=[D,0n],b=[-c,1n];
 for(;;){
  if(dot(b,b)<dot(a,a))[a,b]=[b,a];
  const n=dot(a,a), z=dot(a,b);
  if(2n*abs(z)<=n)return a;
  const q=(z<0n?-1n:1n)*((2n*abs(z)+n)/(2n*n));
  b=b.map((x,i)=>x-q*a[i]);
 }
}
let D=1n,N=3n,c=0n,old=null,lastD=null,changes=0,floor=[],least=Infinity,latest=[];
for(let k=1;k<=256;k++){
 if(k>1){
  N*=3n;
  const digits=[0n,1n,2n].filter(j=>pow(-2n,c+j*D,N)===mod(-5n,N));
  if(digits.length!==1)throw Error("bad lift "+k);
  c+=digits[0]*D;D*=3n;
 }
 const s=shortest(D,c);
 if(mod(s[0]+c*s[1],D)!==0n)throw Error("bad lattice "+k);
 const norm=dot(s,s),rat=Number(norm)/Number(D);
 if(rat<least){least=rat;floor=[k,rat]}
 if(old&&det(old,s)!==0n){
   if(abs(det(old,s))<lastD||3n*dot(old,old)<lastD)throw Error("bad crossing "+k);
   changes++;latest.push(k-1);if(latest.length>12)latest.shift();
 }
 old=s;lastD=D;
}
console.log(JSON.stringify({changes,latest,floor}));