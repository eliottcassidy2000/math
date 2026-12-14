'use strict';
const memo=new Map();
function f(H,j){if(H<=1)return 0;if(!j)return Infinity;let key=[H,j].join();if(memo.has(key))return memo.get(key);let N=3**j,best=Infinity;for(let d=0;d<N;d++){let groups=new Map();for(let x=0;x<H;x++){let z=(x+d)%N,v=0;while(v<j&&z%3===0){z/=3;v++}let k=v===j?`${j},0`:`${v},${z%3}`;groups.set(k,(groups.get(k)||0)+1);}let cost=1;for(let [key,n] of groups){let v=Number(key.split(",")[0]);let sub=j-Math.min(j,v+1);cost=Math.max(cost,1+f(n,sub));}best=Math.min(best,cost);}memo.set(key,best);return best;}
let checked=0;
for(let j=1;j<=5;j++) for(let H=1;H<=3**j;H++){
  let k=0;
  while((3**(k+1)-1)/2<H)k++;
  if(f(H,j)!==k) throw Error(`Mismatch at level ${j}, interval ${H}`);
  checked++;
}
console.log({checked, interval40:f(40,4), interval41:f(41,4)});
