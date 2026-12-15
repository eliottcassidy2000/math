// node gilbreath_three_half_gap_rail_replay.js
const assert = require("node:assert/strict");
let seed=91738791; const rand=n => ((seed=(Math.imul(1664525,seed)+1013904223)>>>0)>>>8)%n;
let checks=0, active=0;
for(let n=0;n<80000;n++){
  let k=11+2*rand(10), K=k+1, b=rand(2), d=b, a=rand(2);
  let B,C,D; let tape=Array.from({length:K},(_,i)=>2*(i===0?1-b:i===K-2?0:i===K-1?1-d:1));
  const signs=[[],[],[]]; let left=b?0:rand(6), clamp=3+rand(4);
  for(let j=2;j<=K;j++){
    let row=[];for(let i=0;i<tape.length-1;i++){
      let rail=i===0?0:i===tape.length-3?1:i===tape.length-2?2:-1;
      let minus=j<=clamp && rail>=0 && (rail===0?j===left:rand(2)===1) && tape[i]>=tape[i+1] && tape[i+1]>0;
      if(minus) signs[rail].push(j);
      row.push(tape[i]+(minus?-1:1)*tape[i+1]);
    }tape=row; (K===j ? (B=tape[0]/2) : j===K-1 ? (C=tape[0]/2) : j===K-2 ? (D=tape[0]/2) : 0);
  }
  const r=2**k-B,E=r-k;if(E<2||E%2||r>=k*(k-1)/2)continue;
  let H=3;while(2**(H-1)<=2*H+3*E)H++;let J=H-1;if(signs.flat().some(j=>j>J))continue;
  let l=2**(K-3)-D, v=2**(K-3)-(C-D), w=r-l-(K-J)*v;
  assert.equal(l%2,b);
  const ls=l-b; assert.deepEqual(ls?[Math.log2(ls)+1]:[],signs[0]);
  const got=[[],[]];
  for(let j=J;j>=2;j--){
    let U=2**(j-1), V=Math.min(v,U-v), z=w-V, W=Math.min(z,U-z);
    if(v>U/2)got[0].unshift(j);
    if(z>U/2){assert.ok(V<=W);got[1].unshift(j);}
    [v,w]=[V,W];
  }
  assert.deepEqual([v,w],[1,d]);assert.deepEqual(got,signs.slice(1));
  checks++;if(got[0].length)active++;
}
console.log({checks,active});