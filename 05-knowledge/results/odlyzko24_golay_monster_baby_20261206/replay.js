'use strict';
const gamma=[14.134725142,21.022039639,25.01085758,30.424876126,32.935061588,37.586178159,40.918719012,43.327073281,48.005150881,49.773832478,52.970321478,56.446247697,59.347044003,60.831778525,65.112544048,67.079810529,69.546401711,72.067157674,75.704690699,77.144840069,79.33737502,82.910380854,84.735492981,87.425274613];
function phase(t){
 const b=t/2,a=32.25,r=Math.hypot(a,b),v=Math.atan2(b,a);
 let l=(a-.5)*v+b*(Math.log(r)-1-Math.log(Math.PI));
 for(const [p,c] of [[1,1/12],[3,-1/360],[5,1/1260]])l+=c*Math.sin(-p*v)/r**p;
 for(let j=0;j<32;j++)l-=Math.atan2(b,j+.25);
 return -4*l;
}
const ok=(b,m)=>{if(!b)throw Error(m);};
function weight(x){let i=0;while(x){x&=x-1;i++;}return i;}
const g=0x0ae3;
const words=Array.from({length:4096},(_,q)=>{
 let x=0;
 for(let i=0;i<12;i++)if(q>>i&1)x^=g<<i;
 return x|((weight(x)%2)<<23);
});
const histogram=arr=>arr.reduce((h,x)=>(h[x]=(h[x]||0)+1,h),{});
const wh=histogram(words.map(weight));
ok(JSON.stringify(wh)==='{"0":1,"8":759,"12":2576,"16":759,"24":1}','Golay weight enumerator');
const mask=0x555555, info=new Map(words.map(x=>[x&mask,x]));
ok(info.size===4096,'alternating marking rank');
const p=gamma.map(phase),tau=2*Math.PI,mod=x=>(x%tau+tau)%tau;
const bits=a=>p.reduce((m,x,j)=>m|((Math.cos(x-a)>=0?1:0)<<j),0);
const w=bits(0),c=info.get(w&mask),d=weight(w^c);
ok(w===0xcb8c67&&c===0x6b0ccd&&d===7,'replay seven holdout errors');
const B=p.flatMap(x=>[mod(x+Math.PI/2),mod(x-Math.PI/2)]).sort((a,b)=>a-b);
const widths=B.map((x,i)=>(B[i+1]??(B[0]+tau))-x);
const dh=histogram(B.map((z,i)=>{
 const v=bits(z+widths[i]/2);
 return Math.min(...words.map(x=>weight(v^x)));
}));
ok(JSON.stringify(dh)==='{"2":2,"3":24,"4":22}','rotation sweep');
const crossed=[29,41,59,71].map(q=>gamma.filter(t=>t<q).length);
ok(crossed.join()==='3,7,12,17','new prime crossings');
console.log({golayWeights:wh,infoRank:Math.log2(info.size),distance:d,bad:[...p.keys()].filter(i=>((c^w)>>i)&1).map(i=>i+1),rotationDistances:dh,minimumCellWidth:Math.min(...widths),crossed});
