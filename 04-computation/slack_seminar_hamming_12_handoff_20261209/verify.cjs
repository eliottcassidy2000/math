'use strict';
function verify(records) {
 const n0=4095,s=12,P=0x1053,A=[],seen=new Set();let x=1;
 for(let j=0;j<n0;j++){if(!x||seen.has(x))throw Error("field");seen.add(x);A.push(x);x<<=1;if(x&4096)x^=P;}
 if(x!==1)throw Error("period");
 const gcd=(a,b)=>b?gcd(b,a%b):a, done=new Set();let maxB=0;
 for(const [n,a,b,k,raw] of records){
  if(!Number.isInteger(n)||n<2049||n>4095||done.has(n)||!(0<a&&a<b&&b<n)||gcd(k,n0)!==1||raw.length!==(b-s)*9||!(/^[0-9a-f]*$/.test(raw))|| (1^A[a*k%n0]^A[b*k%n0]))throw Error("header "+n);
  const cap=new Uint8Array(n), rem=[], basis=[], f=(1n<<BigInt(b))|(1n<<BigInt(a))|1n, high=1n<<BigInt(b);let p=1n;
  for(let i=0;i<n;i++){cap[i]=3-Number(i<n-b)-Number(i>=a&&i-a<n-b)-Number(i>=b&&i-b<n-b);rem[i]=p;p<<=1n;if(p&high)p^=f;}
  for(let d=0;d<raw.length;d+=9){
   const i=parseInt(raw.slice(d,d+3),16),j=parseInt(raw.slice(d+3,d+6),16),k0=parseInt(raw.slice(d+6,d+9),16);
   if(!(0<=i&&i<j&&j<k0&&k0<n)||!cap[i]||!cap[j]||!cap[k0]||(A[i*k%n0]^A[j*k%n0]^A[k0*k%n0]))throw Error("triple "+n);
   cap[i]--;cap[j]--;cap[k0]--;
   let z=rem[i]^rem[j]^rem[k0];while(z){let v=z.toString(2).length-1;if(basis[v])z^=basis[v];else {basis[v]=z;break;}}
   if(!z)throw Error("rank "+n);
  }
  done.add(n);maxB=Math.max(maxB,b);
 }
 for(let n=2049;n<=4095;n++)if(!done.has(n))throw Error("missing "+n);
 return {checked:done.size,min:2049,max:4095,maxSeedDegree:maxB};
}
const records = [1,2,3,4].flatMap(i=>require('./witnesses_'+i+'.json'));
console.log(JSON.stringify(verify(records)));
