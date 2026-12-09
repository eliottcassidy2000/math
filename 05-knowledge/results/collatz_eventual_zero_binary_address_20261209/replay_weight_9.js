"use strict";
// Exact low-to-high cylinder cover continuing replay.js from weight 8 to 9.
// Use DFS to avoid holding an entire level of the 258,919,549-node tree.
const assert=(b,s)=>{if(!b)throw Error(s);};
const cap=9, ht=634;
const powers=Array.from({length:ht+1},(_,i)=>1n<<BigInt(i));
const stack=[[0n,0n,1n,0,0]];
const best=Array(cap+1).fill(0), smallest=Array(cap+1).fill(null);
let leaves=0,nodes=0;
while(stack.length){
  const [n,x,p,w,j]=stack.pop(); nodes++;
  assert(j<ht,"uncovered branch at claimed cap");
  for(let b=0;b<=1 && w+b<=cap;b++){
    const m=b?n+powers[j]:n, y=b?x+p:x;
    const odd=y&1n, pp=odd?3n*p:p, z=odd?(3n*y+1n)>>1n:y>>1n;
    const ww=w+b, jj=j+1;
    if(pp>powers[jj]) stack.push([m,z,pp,ww,jj]);
    else {
      leaves++;
      if(m>1n) assert(z<m,"coefficient cut without descent");
      else if(m===1n) assert(jj===2&&z===1n&&pp===3n,"exception 1");
      else assert(jj===1&&z===0n&&pp===1n,"exception 0");
      if(jj>best[ww] || (jj===best[ww] && m<smallest[ww])){
        best[ww]=jj; smallest[ww]=m;
      }
    }
  }
}
const bits=smallest[9].toString(2).split("").reverse().flatMap((d,i)=>d==="1"?[i]:[]);
assert(JSON.stringify(best)==="[1,2,4,7,59,137,214,365,552,634]","maxima");
assert(JSON.stringify(bits)==="[0,1,2,6,39,47,98,339,440]","witness");
assert(leaves===12331488&&nodes===258919549,"tree totals");
console.log(JSON.stringify({cap,best,bits,leaves,nodes,smallest:smallest.map(String)}));
