// Prime-three base orbit for the two transitive interleaved letters.
'use strict';
const letters=[[1,2,16,16],[1,2,32,32]];
function orbit(m){
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const q=[[1%m,4%m]],seen=new Set([q[0].join()]);
 for(let j=0;j<q.length;j++)for(const [a,b,c,d] of letters){
    const [x,y]=q[j],v=[(a*x+b*y)%m,(c*x+d*y)%m],k=v.join();
    if(!seen.has(k)){q.push(v);seen.add(k)}
 }
 let n=0;for(let a=0;a<m;a++)for(let b=0;b<m;b++)if(gcd(gcd(a,b),m)===1){
    n++;if(!seen.has([a,b].join()))throw Error('missing primitive pair');
 }
 if(q.length!==n)throw Error('not primitive');
 console.log(m+' : '+q.length+' primitive pairs');
}
for(const m of [3,9,27,21,45,63,99,189])orbit(m);
