'use strict';
const ok=(b,s)=>{if(!b)throw Error(s)};
const mod=(x,n=27)=>(x%n+n)%n;
const inv=(x,n=27)=>{for(let i=1;i<n;i++)if(mod(x*i,n)===1)return i;throw Error('not a unit');};
const R=t=>mod(1-inv(t)), S=t=>mod(-2*t), Q=t=>mod(t+9);
const cross=m=>mod((m-1)*inv(m+1));
for(let m=0;m<27;m+=3){
 const t=cross(m),w=mod((t+1)/3,3);
 ok(w===Math.floor(w),'middle digit');
 ok(S(t)===mod(R(t)+(w===1?9:0)),'isolated carry');
 ok(R(R(R(t)))===t&&S(S(S(t)))===Q(t)&&R(Q(t))===Q(R(t)),'orders');
 ok(cross(mod((3-m)*inv(3*m-1)))===S(t),'twin center transport');
 const orbit=new Set();for(let i=0,x=t;i<9;i++,x=S(x))orbit.add(x);
 ok(orbit.size===9,'native regular');
 const grid=new Set();for(let i=0,x=t;i<3;i++,x=R(x))for(let j=0,y=x;j<3;j++,y=Q(y))grid.add(y);
 ok(grid.size===9,'split regular');
}
let freq=[0,0,0];
for(let k=1;k<=18;k++){
 const a=2**k-(-1)**k;
 freq[a%27===0?2:a%9===0?1:0]++;
}
ok(freq.join()==='12,4,2','valuation histogram');
console.log('Nine centers, single ternary carry, two regular clocks, and dyadic valuations verified.');
