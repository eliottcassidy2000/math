"use strict";
function parts(rem,k,lo){
 if(k===0)return rem===0?[[]]:[];
 const out=[];
 for(let s=lo;s*k<=rem;s++)for(let p of parts(rem-s,k-1,s))out.push([s,...p]);
 return out;
}
const rows=[];
for(const p of parts(32,8,0)){
 let internal=p.reduce((m,z)=>m+z*(z-1)/2,0);
 if(internal>50)continue;
 const odd=p.reduce((m,z)=>m+(z%2===0?z:0),0);
 rows.push([p,internal,odd,50-internal]);
 if(internal===49&&[0,16,32].some(w=>Math.abs(w-odd)<=2))throw Error("parity gap");
}
if(JSON.stringify(rows)!=="[[[3,3,4,4,4,4,5,5],50,16,0],[[3,4,4,4,4,4,4,5],49,24,1],[[4,4,4,4,4,4,4,4],48,32,2]]")throw Error(JSON.stringify(rows));
const q=64,inc=31,flats=126;
let bound=0;while(inc*bound<52*flats)bound+=2;
if(bound!==212)throw Error("bound");
console.log({rows,bound});

const E=31*212-63*104;
const lower=Math.ceil((212-104-E)/32),upper=Math.floor((212-104+E)/32);
const odds=63-(212-63*lower);
if(E!==20||lower!==3||upper!==4||odds!==40||[0,32].includes(odds))throw Error("directional parity");
console.log({excluded:212,E,lower,upper,odds,newBound:214});

function residualPossible(n,M){
 if(n===0||M===1)return true;
 for(let w=Math.ceil(n/2/M)*M;w<=n;w+=M)
   if(residualPossible(n-w,M/2))return true;
 return false;
}
const budget=(31*214-126*52)/2;
if(budget!==41||residualPossible(41,16)||residualPossible(49,16))throw Error("residual exclusion");
console.log({excluded:214,divisibleLengths:[41,49],newBound:216});
