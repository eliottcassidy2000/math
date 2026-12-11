const assert=require('node:assert/strict');
let checked=0;
for(let c=3;c<=12;c++)for(let r=3;r<=c;r++)for(let d=2;d<=16;d++){
 const m=Math.ceil(c*d/r),all=(1<<c)-1;
 const starts=Array.from({length:c},(_,i)=>Math.floor((i+1)*m/c)-Math.floor(i*m/c));
 const masks=starts.map((_,i)=>Array.from({length:r},(_,j)=>1<<((i+j)%c)).reduce((a,b)=>a|b));
 let min=m;
 for(let A=1;A<all;A++)if(A&1){
   const dist=masks.reduce((s,g,i)=>s+((g&A)&&(g&~A)?starts[i]:0),0);
   min=Math.min(min,dist);checked++;
 }
 assert.equal(min>=d,true);
 assert.equal(starts.reduce((a,b)=>a+b,0),m);
}
console.log(checked+' exact cut checks for the optimal report construction.');