// Scale 33: check even-copy mass parity and the rescaled double wells.
const A=Math.abs;
function C(s,D,x,y,z,forced=false){
 const r=4,m=(r+s)/2,a=33*m+D,b=33+D;
 return a*A(x-z)+b*A(y-z)-33*(1+m)*A(z)+33*A(r*x+y)+(forced?66:33)*A(s*x+y)+(33*r-a)*A(x)+(33-b)*A(y);
}
let tested=0;
for(const D of [5,6])for(let s=4;s<=64;s+=4)for(let x=-15;x<=15;x++)for(let y=-15;y<=15;y++)for(const forced of [false,true]){
 const v=Math.min(...[0,x,y].map(z=>C(s,D,x,y,z,forced)));
 if(v<0||(v===0)!==(y===-s*x||(!forced&&y===-4*x)))throw Error('gate');
 tested++;
}
for(let n=1;n<200;n++){
 const d=(rail,i)=>5+((rail+i)%2);
 for(let i=1;i<n;i++)for(let rail=0;rail<2;rail++){
   if((d(rail,i-1)+d(rail,i))%2!==1)throw Error('internal parity');
 }
 for(const i of [0,n-1])if((d(0,i)+d(1,i))%2!==1)throw Error('endpoint parity');
}
console.log({tested});
