// Exceptional projective images and finite primitive-vector controls.
'use strict';
const base=[[1,2,16,16],[3,6,24,24]];
for(const p of [5,7,31]){
 const mul=([a,b,c,d],[e,f,g,h])=>[(a*e+b*g)%p,(a*f+b*h)%p,(c*e+d*g)%p,(c*f+d*h)%p];
 const inv=Array(p).fill(0);for(let x=1;x<p;x++)for(let y=1;y<p;y++)if(x*y%p===1)inv[x]=y;
 const norm=x=>{const z=inv[x.find(a=>a)];return x.map(y=>y*z%p)};
 const Q=[[1,0,0,1]],seen=new Set([Q[0].join()]);
 for(let i=0;i<Q.length;i++)for(const A of base){
    const B=norm(mul(A,Q[i])),k=B.join();
    if(!seen.has(k)){seen.add(k);Q.push(B)}
 }
 if(Q.length!==p*(p*p-1))throw Error('exceptional projective image');
 console.log('PGL2('+p+') size '+Q.length);
}
for(const m of [25,35,49,55,77,125,175]){
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const C=[[1,4]],s=new Set([C[0].join()]);
 for(let i=0;i<C.length;i++)for(const [a,b,c,d] of base){
    const z=[(a*C[i][0]+b*C[i][1])%m,(c*C[i][0]+d*C[i][1])%m],k=z.join();
    if(!s.has(k)){s.add(k);C.push(z)}
 }
 let number=0;for(let a=0;a<m;a++)for(let b=0;b<m;b++)if(gcd(gcd(a,b),m)===1){
    if(!s.has([a,b].join()))throw Error('missing primitive vector');
    number++;
 }
 if(s.size!==number)throw Error('non-primitive vector');
 console.log('primitive vector orbit mod '+m+': '+number);
}
