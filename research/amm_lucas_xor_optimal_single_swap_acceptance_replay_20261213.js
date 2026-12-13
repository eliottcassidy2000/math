const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s};
let tests=0;
for(let n=2;n<=8;n++)for(let k=1;k<n;k++)for(let w=0;w<=n;w++){
 const A=(1<<k)-1, all=Array.from({length:1<<n},(_,i)=>i).filter(x=>pop(x)===w);
 const E=all.filter(x=>!(pop(x&A)&1));const O=all.filter(x=>pop(x&A)&1);
 const M=new Map();
 function aug(x,S){for(const y of O){const d=x^y;if(pop(d)!==2||pop(d&A)!==1||S.has(y))continue;S.add(y);if(!M.has(y)||aug(M.get(y),S)){M.set(y,x);return true}}return false;}
 for(const x of E)aug(x,new Set());
 if(M.size!==Math.min(E.length,O.length))throw Error(JSON.stringify([n,k,w]));
 tests++;
}
console.log(tests);
