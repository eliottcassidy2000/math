let checks=0;
const dg=x=>x.toString(2).length-1;
const md=(a,b)=>{while(a&&dg(a)>=dg(b))a^=b<<BigInt(dg(a)-dg(b));return a};
const mul=(a,b,m)=>{let s=0n;while(b){if(b&1n)s^=a;a<<=1n;b>>=1n;}return md(s,m)};
const pw=(x,n,m)=>{let r=md(1n,m);while(n){if(n&1n)r=mul(r,x,m);x=mul(x,x,m);n>>=1n;}return r};
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let w=1;w<=10;w++){
 let L=BigInt(2**Math.ceil(Math.log2(w)));
 for(let j=1;j<w;j++){let u=(1n<<BigInt(j))-1n;L=L/gcd(L,u)*u;}
 for(let f=1n;f<1n<<BigInt(w);f++){
  let b=(f<<1n)^f;while(!(b&1n))b>>=1n;
  if(pw(2n,L,b)!==md(1n,b))throw Error([w,String(f)]);
  checks++;
 }
}
if(checks!==2036)throw Error(checks);
console.log(checks);
