const B=j=>1n<<BigInt(j);
function F(u){let f=0n;for(;u;u>>=1n)if(!(u&1n))f+=(u>>1n)+(u>>1n&1n);return f;}

function rev(w,b){let r=0n;for(let i=0;i<b;i++,w>>=1n)r=2n*r+(w&1n);return r;}
const specs=[
 {a:27n,h:11n,c:1n,min:40n,max:56n,scale:1024n,shift:640n,low:1000n,high:2300n},
 {a:71n,h:23n,c:23n,min:96n,max:128n,scale:4096n,shift:3000n,low:6000n,high:13000n}
];
const check=(x,m)=>{if(!x)throw Error(m);};
const H=(s,u)=>37n+s.a*u+s.h*F(u)+s.c*(u&1n);
const prime=p=>{if(p<2n)return false;for(let k=2n;k*k<=p;k++)if(p%k===0n)return false;return true;};
function test(s,A,w,b){
 const n=B(b),l=s.scale*n,U=A*l*n+w,y=H(s,U);
 const K=(s.a+s.h)*n-s.h*rev(w,b),v=(y+s.shift*n)/l;
 check(v===A*K&&y>s.low*l*n*n&&y<s.high*l*n*n,'decode and width band');
 return y;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function correction(s,p,M,target){
 let m=M,a=0;while(m%2n===0n){m/=2n;a++;}
 let r=Math.max(1,a);while(B(r)%m!==1n%m)r++;
 const step=B(r),mask=step-1n;
 p=p*16n+2n; // fixed interior 0010
 let v=0n,g=gcd(s.h,m);
 while((37n+s.a*(p*step+v)+s.c-target)%g!==0n)v++;
 check(v<step,'free digits fit');
 let u=(p*step+v)*step+mask;
 const D=(step-1n)*u+1n,slots=M/gcd(M,s.h*D)-1n;
 let k=0n;while(k<=slots&&(H(s,u)+k*s.h*D-target)%M!==0n)k++;
 check(k<=slots,'solvable residue correction');
 for(let j=0n;j<slots;j++)u=u*step*step+(j<k?mask:step*step-1n);
 const width=4+2*r*(1+Number(slots));
 check((u>>BigInt(width))===p/16n&&(H(s,u)-target)%M===0n,'fixed width and residue');
 return [u,width];
}
for(const s of specs){
 let n=0;
 for(let b=5;b<=9;b++){
  const z=B(b),seen=new Set;
  for(let A=s.min*z+1n;A<s.max*z;A+=2n)if(prime(A))for(let w=5n;w<z;w+=32n){
   const p=test(s,A,w,b);check(!seen.has(p),'no collision');seen.add(p);n++;
  }
 }
 for(let m=1n;m<=24n;m++)for(let r=0n;r<m;r++)if(m%2n||r%2n){
  const [v,k]=correction(s,275n,m,r),b=k+3,z=B(b);
  let A=s.min*z+1n;
  // A prime prefix is unnecessary for testing cut height and exact product algebra.
  const [full,width]=correction(s,A*s.scale*z*8n+3n,m,r);
  check(width===k&&(H(s,full)-r)%m===0n,'same bank for every prefix');
  check(full/(s.scale*z*z)===A,'leading prefix untouched');
  test(s,A,full%z,b);
 }
 console.log(n+' disjoint exact height checks; residue banks checked through modulus 24.');
}
const h=H(specs[0],1364197381n);
check(h===42460634129n&&7n*h===297224438903n&&prime(h),'prime-septuple pair');
