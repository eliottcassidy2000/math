"use strict";
const mod=(x,m)=>(x%m+m)%m;
for(let h=1;h<=5;h++){
 const m=2**h,R=Array.from({length:m},(_,i)=>i),pairs=R.flatMap(x=>R.map(y=>[x,y]));
 const key=a=>a.join(",");
 const N=new Set(pairs.map(([a,b])=>key([mod(a+b,m),mod(a+b,m)])));
 const D=new Set(pairs.map(([a,b])=>key([mod(a-b,m),mod(b-a,m)])));
 if(N.size!==m||D.size!==m)throw Error("swap norm");
 if(pairs.filter(([a,b])=>a===b).some(a=>!N.has(key(a))))throw Error("even swap Tate");
 if(pairs.filter(([a,b])=>mod(a+b,m)===0).some(a=>!D.has(key(a))))throw Error("odd swap Tate");
 if(R.filter(a=>mod(2*a,m)===0).length!==2||new Set(R.map(a=>mod(2*a,m))).size!==m/2)throw Error("fixed Tate");
 if(mod(m, m)!==0)throw Error("odd reduction");
}
for(let k=1;k<=12;k++){
 const a=2**k;
 const fix=Array.from({length:a},(_,i)=>i).filter(x=>mod(-x,a)===x);
 if(key2(fix)!==key2([0,a/2]))throw Error("inversion fixed slots");
}
function key2(a){return a.join(",");}
console.log("PASS: swapped slots exact, fixed slots each give one norm bit in both degrees.");
