"use strict";
const ok=(x,s)=>{if(!x)throw Error(s)};
const pos=x=>Math.max(0,x);
const K=(v,h=1)=>(pos(v)-3*pos(v-h)+3*pos(v-2*h)-pos(v-3*h))/h**3;
const knots=[0,1,2,3].map(x=>K(x));ok(knots.join()==="0,1,-1,0","signed spline");
for(let j=-8;j<=32;j++)ok(K(j/8)===-K(3-j/8),"square-flat symmetry");
let a=1,b=3;for(let j=0;j<50;j++){const m=(a+b)/2;if(Math.exp(m)<1+3*m)a=m;else b=m;}
const x=(a+b)/2,F=x/(1-Math.exp(-x))**3;
ok(x>1.9&&x<1.91,"optimal scale");
console.log({knots,minimizer:x,normalizedMinimum:F,relativeWindows:[1,2,4,8]});
