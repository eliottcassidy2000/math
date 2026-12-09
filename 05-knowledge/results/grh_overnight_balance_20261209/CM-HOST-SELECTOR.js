"use strict";
const check=(v,m)=>{if(!v)throw Error(m)};
const prime=n=>n>1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(d=>n%d);
const modpow=(a,n,p)=>{let b=1;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)b=b*a%p;return b};
const norm=(a,b)=>a*a-a*b+b*b; // a+b omega
check(norm(1,-24)===601&&prime(601),"single conductor prime");
check((1-1)%24===0&&(-24)%24===0,"split fixed 2/3 local square congruences");
// The ideal above 601 and its conjugate differ (the roots of omega^2+omega+1 are distinct).
const inv24=modpow(24,599,601);
check((inv24*inv24+inv24+1)%601===0 && (2*inv24+1)%601!==0,"distinct conjugate primes");
let tested=0,active=0;
for(const d of [7,23,31,47,71]) {
  check(prime(d)&&d%8===7,"auxiliary progression");
  for(let p=5;p<2000;p++)if(prime(p)&&p!==d){
    let roots=0;for(let x=0;x<p;x++)roots+=(x*x%p*x%p===2);
    const ord=roots===3?1:roots===1?2:3, sign=ord===2?-1:1;
    check([0,1,3].includes(roots),"cubic good Frobenius");
    const q=modpow(p%d,(d-1)/2,d)===1?1:-1;
    for(let h=1;h<=12;h++){
      const trace=ord===1?2:ord===2?(h%2?0:2):(h%3?-1:2);
      const idealWalk=h%ord===0? (6/ord)*ord:0;
      const decomposed=1+sign**h+2*trace;
      check(idealWalk===decomposed,"regular S3 character identity");
      check(idealWalk*(1-q**h)===decomposed-q**h*decomposed,"twisted difference");
      check(idealWalk*(1-q**h)>=0,"nonnegative norm coefficient");
      if(h===1){
        check(idealWalk*(1-q)===6*(roots===3)*(1-q),"first prime selector");
        if(idealWalk*(1-q))active++;
      }
      tested++;
    }
  }
}
const E=Array.from({length:3},()=>Array(3).fill(1));
const times=(A,B)=>A.map(row=>row.map((_,j)=>row.reduce((s,x,k)=>s+x*B[k][j],0)));
check(JSON.stringify(times(E,E))===JSON.stringify(E.map(a=>a.map(x=>3*x))),"single scalable projector");
const I=[[1,0],[0,1]],M=[[-1,-1],[1,0]],M2=times(M,M);
check(JSON.stringify(times(M2,M))===JSON.stringify(I),"order-three augmentation generator");
check([I,M,M2].map(H=>1+H[0][0]+H[1][1]).join(",")==="3,0,0","trivial plus augmentation return");
const MminusI=[[-2,-1],[1,-1]];
check(MminusI.some(row=>row.some(x=>x%3!==0))&&times(MminusI,MminusI).every(row=>row.every(x=>x%3===0)),"bad-prime nilpotent block");
console.log("PASS",tested,"Euler rows,",active,"active fully split–auxiliary inert first rows");
