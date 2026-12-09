"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
const C=Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>{
 if(i===j)return 0;if(i===5||j===5)return 1;return [1,4].includes((i-j+5)%5)?1:-1;}));
const wt=x=>x.toString(2).replace(/0/g,'').length, flip=x=>((x&63)<<6)|(x>>6);
const H=new Set();
for(let n=0;n<729;n++){let a=n;const x=C.map(()=>{let b=a%3;a=a/3|0;return b}),y=C.map(r=>r.reduce((s,c,i)=>s+c*x[i],0)%3);
 const h=[...x,...y].reduce((s,b,i)=>s+((b!==0)<<i),0);if(wt(h)===6)H.add(h)}
assert(H.size===132,'Witt hexads');const pentads=new Set();
for(const h of H)for(let j=0;j<12;j++)if(h>>j&1){const f=h^(1<<j);assert(!pentads.has(f),'unique pentad');pentads.add(f)}
assert(pentads.size===792,'all pentads');
const trans=[...H].filter(x=>flip(x)===(4095^x));assert(trans.length===12,'complementing');
const D=trans.map(x=>x&63);assert(D.every(x=>[1,5].includes(wt(x))),'marked duad');
const halves=Array.from({length:64},(_,j)=>j).filter(m=>D.every(x=>[1,5].includes(wt(m^x))));
assert(halves.join()==='0,63','intrinsic frame');
const sizes=[4154781481226426191177580544000000n,808017424794512875886459904961710757005754368000000000n],lists=sizes.map(o=>{let a=[];for(let k=1n;(1n<<k)-1n<=o;k++)if(o%((1n<<k)-1n)===0n)a.push(Number(k));return a});
assert(lists[1].join()===lists[0].join()+',20','complete period scan');
const cycles=[],seen=new Set([0]);for(let x=1;x<19;x++)if(!seen.has(x)){const C=[];let y=x;while(!seen.has(y)){seen.add(y);C.push(y);y=11*y%19}cycles.push(C)}
assert(cycles.length===6&&cycles.every(c=>c.length===3),'ternary fibres');
console.log(JSON.stringify({hexads:H.size,complemented:trans.length,halves,lists,cycles}));