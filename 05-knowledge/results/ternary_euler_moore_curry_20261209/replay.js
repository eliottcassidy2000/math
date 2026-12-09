// node replay.js

const ok=(q,s)=>{if(!q)throw Error(s)};
const md=(x,m)=>(x%m+m)%m;
const pow=(x,n,m)=>{let z=1;for(;n;n=Math.floor(n/2),x=x*x%m)if(n&1)z=z*x%m;return z;};
const order=(m,d)=>{let seen=new Uint8Array(m),out=[];for(let i=0;i<m;i++)if(!seen[i]){
let t=0;for(let j=i;!seen[j];j=(j+d)%m){seen[j]=1;t++;}out.push(t);
}return out;};
for(let m of [1,3,9,16,25,49,225]) {
 ok(order(3*m,1).join()==='' + 3*m,'unit lift');
 ok(order(9*m,9).length===9&&order(9*m,9).every(q=>q===m),'scaled lift');
}
for(let e=1;e<=10000;e++){
 let n=e,c=1,tot=0;for(;;){const d=n%3===0;tot+=(d?-2:1)*c;if(!d)break;n/=3;c*=3;}
 ok(tot===1,'log Euler signed budget');
}
for(let m=3;m<=3**8;m*=3){
 const h=y=>{let z=y,k=0;while(z&&z%3===0){z/=3;k++;}return y*pow(2,k,m)%m;};
 const space=[...Array(m).keys()];
 ok(new Set(space.map(h)).size===m,'Colllatz marking permutation');
 for(let y of space){const u=(3*y*((m+1)/2))%m;ok(h(u)===3*h(y)%m,'Collatz conjugacy');
  for(let z of [0,1,md(y+3,m)]){let d=md(y-z,m),e=md(h(y)-h(z),m);while(d&&d%3===0){d/=3;ok(e%3===0,'distance');e/=3;}ok(!d?!e:!!(e%3),'valuation equality');}}
}
const projective=(u,v,m)=>{
 u=md(u,m);v=md(v,m);
 if(v%3)return [u*pow(v,2*m/3-1,m)%m,1];
 ok(u%3!==0,'primitive pair');return [1,u===1?v:v*pow(u,2*m/3-1,m)%m];
};
for(let m=3;m<=3**6;m*=3){
 const M=3*m;
 for(let t=0;t<m;t++){
  const slopes=[[t,1]];if(t%3===0)slopes.push([1,t]);
  for(const [x,y] of slopes){
   const R=[];
   for(let k=0;k<3;k++){
    if(y===1)R.push(projective(x+2*k*m,y,M));
    else{
     // A has N^2=0 for A=I+N, so A^(M-1) is A^-1 mod M.
     const X=2*x-y,Y=x,U=X+2*k*m*Y,V=Y;
     const n=M-1;
     R.push(projective(U+n*(U-V),V+n*(U-V),M));
    }
   }
   ok(new Set(R.map(x=>x.join())).size===3,'distinct projective lifts');
   R.forEach(([a,b])=>ok(projective(a,b,m).join()===[x,y].join(),'same projective parent'));
  }
 }
}
let poly=[1];for(let j=0,m=1;j<7;j++,m*=3){let z=Array(3*m).fill(0);for(let i=0;i<m;i++)for(let t=0;t<3;t++)z[i+t*m]+=poly[i];
 ok(z.every(x=>x===1),'digits fill exponents');poly=z;}
console.log('Moore permutation, signed Euler log, 3-adic Collatz, positive Berggren lifts and ternary factor checks pass.');

const fib=[0n,1n];for(let i=2;i<=128;i++)fib.push(fib[i-1]+fib[i-2]);
const luc=i=>fib[i-1]+fib[i+1];
const cuts=[2,4,8,16,32];
for(const a of cuts){
 ok(fib[2*a]===fib[a]*luc(a)&&fib[a]%2n===1n&&luc(a)%2n===1n,'odd Fibonacci Moore tower');
 if(5*a<fib.length)ok(fib[5*a]===fib[a]*(luc(a)**4n-3n*((a%2)?-1n:1n)*luc(a)**2n+1n),'quintic index lift');
}
ok(cuts.map(a=>fib[a]).slice(0,4).join()==='1,3,21,987','Fibonacci cut ladder');
for(let a=3;a<125;a++)ok(fib[a+2]<3n*fib[a]&&3n*fib[a]<fib[a+3],'no further ternary Fibonacci cover');
console.log('Odd mixed-radix Fibonacci cuts, arities, and the non-ternary obstruction pass.');

