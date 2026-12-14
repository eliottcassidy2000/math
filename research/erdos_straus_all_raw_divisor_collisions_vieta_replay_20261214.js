const N=12000, M=12;
let comparisons=0, collisions=0, far=0, primeFar=0, examples=[];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const prime=x=>{if(x<2)return false;for(let p=2;p*p<=x;p++)if(x%p===0)return false;return true;};
const divisSq=Y=>{let n=Y,d=[1];for(let p=2;p<=n;p++)if(n%p===0){let e=0;while(n%p===0){n/=p;e++;}let old=d;d=[];for(let j=0,x=1;j<=2*e;j++,x*=p)for(const a of old)d.push(a*x);}return d;};
for(let m=4;m<=M;m++){
 const expected=new Map();
 for(let A=1;A*m<=N;A++){
  let u=1,y=A*m,sign=-1,step=0;
  while(y<=N){
   if(sign<0){
    const v=u+m*y-1;
    for(let h=1;h<=A;h++)if(A%h===0){
     if(!expected.has(y))expected.set(y,new Set());
     expected.get(y).add(h*u+':'+h*v);
    }
   }
   u+=m*y+sign;y+=A*m*u;sign=-sign;step++;
  }
 }
 for(let Y=1;Y<=N;Y++){
  comparisons++;const D=m*Y-1, seen=new Map(), wanted=expected.get(Y)||new Set();
  for(const x of divisSq(Y)){
    const key=x%D;
    if(seen.has(key)){
     let S=Math.min(x,seen.get(key)),L=Math.max(x,seen.get(key)),h=gcd(S,L);
     if(L-S!==h*D||!wanted.delete(S+':'+L))throw Error([m,Y,S,L,h]);
     collisions++;
     if(S!==h){far++;if(prime(D)){primeFar++;if(examples.length<9)examples.push([m,Y,D,S,L]);}}
    }
    seen.set(key,x);
  }
  if(wanted.size)throw Error([m,Y,'extra',Array.from(wanted)]);
 }
}
console.log({comparisons,collisions,far,primeFar,examples});
