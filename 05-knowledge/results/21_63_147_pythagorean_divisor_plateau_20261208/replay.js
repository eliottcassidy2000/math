'use strict';
const ck=(yes,msg)=>{if(!yes)throw Error(msg)};
const pos=x=>Math.max(0,x);
const blocks=(a,b)=> (a+1)*(b+1)-pos(a-1)*b-pos(a-2)*pos(b-1)+pos(a-4)*pos(b-2);
for(let a=0;a<=20;a++)for(let b=0;b<=20;b++){
 const S=[];for(let i=0;i<=a;i++)for(let j=0;j<=b;j++)S.push(3n**BigInt(i)*7n**BigInt(j));
 S.sort((a,b)=>a<b?-1:a>b?1:0);
 const starts=S.filter((x,i)=>!i||x>2n*S[i-1]);
 ck(starts.length===blocks(a,b),'number of blocks');
 if(a>=4&&b>=2){
  const N=S.at(-1);
  ck([1n,3n,7n,21n,N/9n,N/3n,N].every((x,i)=>x===starts[i]),'seven starts');
 }
 if(a>=1&&b>=1){
  let sub=[3n,7n],n=21n;
  for(let i=1;i<a;i++){sub.push(n);n*=3n;}
  for(let j=1;j<b;j++){sub=sub.map(d=>7n*d);sub.push(3n);n*=7n;}
  ck(n===S.at(-1)&&new Set(sub).size===sub.length&&sub.every(d=>1n<d&&d<n&&n%d===0n)&&1n+2n*sub.reduce((a,b)=>a+b,0n)===n,'Ross subset');
 }
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
let n=0;
for(let u=1;u<100;u+=2)for(let v=u+2;v<100;v+=2)if(gcd(u,v)===1){
 const c=u*v,r=(v*v-u*u)/2,s=(v*v+u*u)/2;
 ck(c*c+r*r===s*s&&gcd(c,r)===1,'triangle');
 ck(Math.sqrt(s-r)===u&&Math.sqrt(s+r)===v,'inverse');
 n++;
}
let m=[];for(let k=1;k<=128;k++){
 let x=(1n<<BigInt(k))-1n;
 for(const p of [3n,7n])while(x%p===0n)x/=p;
 if(x===1n)m.push(k);
}
ck(m.join()==='1,2,3,6','Mersenne intersections');
console.log('441 divisor grids; '+n+' triangle round trips; Mersenne overlap exponents '+m.join(', '));
