'use strict';
const assert=require('node:assert/strict');
function H(rows){let n=rows.length,N=1<<n,dp=new Int32Array(N*n);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;for(let m=1;m<N;m++){let p=m*n;for(let i=0;i<n;i++)if(dp[p+i]){let j=rows[i]&~m;while(j){let z=j&-j;dp[(m|z)*n+31-Math.clz32(z)]+=dp[p+i];j-=z;}}}let h=0;for(let i=0;i<n;i++)h+=dp[(N-1)*n+i];return h;}
function ext(base,mask){let n=base.length,z=[...base,mask];for(let i=0;i<n;i++)if(!(mask>>i&1))z[i]|=1<<n;return z;}
function* T(n){if(n===1){yield [0];return;}for(const a of T(n-1))for(let i=0;i<1<<(n-1);i++)yield ext(a,i);}
function* next(base,N){for(let i=0;i<1<<base.length;i++){let z=ext(base,i);if(H(z)===N)yield z;}}

function canon(r){const n=r.length,out=r.map(x=>x.toString(2).replace(/0/g,'').length);const keys=out.map((a,i)=>a*1000000 + out.reduce((acc,v,j)=>acc+((r[i]>>j)&1? 7**v :0),0));const order=Array.from({length:n},(_,i)=>i).sort((i,j)=>keys[i]-keys[j]);let best=Infinity;function go(l){if(l===n){let code=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++) code=2*code+((r[order[i]]>>order[j])&1);if(code<best)best=code;return;}for(let k=l;k<n&&keys[order[k]]===keys[order[l]];k++){[order[k],order[l]]=[order[l],order[k]];go(l+1);[order[k],order[l]]=[order[l],order[k]];}}go(0);return best;}
function restrict(r,ids){return ids.map(x=>ids.reduce((s,y,j)=>s+(((r[x]>>y)&1)<<j),0))}
function strong(r){let seen=1;for(let j=0;j<r.length;j++)for(let i=0;i<r.length;i++)if(seen>>i&1)seen|=r[i];if(seen!==((1<<r.length)-1))return false;let t=r.map((_,i)=>r.reduce((a,b,j)=>a+(((b>>i)&1)<<j),0));seen=1;for(let j=0;j<r.length;j++)for(let i=0;i<r.length;i++)if(seen>>i&1)seen|=t[i];return seen===((1<<r.length)-1);}
function idsOf(n,z){return [...Array(n).keys()].filter(i=>z>>i&1);}

const upper=[62,12,88,48,34,6,59];
const x=[62,28,120,48,32,2,59];
const masks={"3":[2,4,1],"5":[6,12,8,1],"13":[22,12,24,17,2],"15":[6,12,24,17,3],"29":[46,28,56,16,33,10],"35":[64,89,91,1,105,15,40],"57":[62,124,24,48,96,68,13],"73":[62,92,120,112,32,66,17],"91":[80,53,1,71,76,29,38],"113":[110,28,56,112,97,66,6],"791":[500,213,384,343,356,462,388,280,2]};
for(const [h,r] of Object.entries(masks)){assert.equal(H(r),+h);assert.ok(strong(r));}
assert.equal(H(restrict(x,[1,2,3,4,5,6])),15);
assert.equal(H(x),29);
const flip=(r,i,j)=>r.map((z,k)=>k===i?z^(1<<j):k===j?z^(1<<i):z);
const b=flip(x,1,4), c=flip(x,2,5);
assert.deepEqual(flip(b,2,5),upper);
const final=ext(upper,2);
assert.deepEqual(final,[190,12,216,176,162,134,187,2]);
assert.deepEqual([x,b,c,upper,final].map(H),[29,35,45,57,113]);
function obs(r){
  const cs={3:[],5:[],7:[]};
  for(let s=0;s<r.length;s++){
    function go(i,used,k){
      if(k>=3&&(k&1)&&(r[i]>>s&1))cs[k].push(used);
      for(let j=s+1;j<r.length;j++)if(!(used>>j&1)&&(r[i]>>j&1))go(j,used|1<<j,k+1);
    }go(s,1<<s,1);
  }
  let d=0;
  for(let i=0;i<cs[3].length;i++)for(let j=i+1;j<cs[3].length;j++)if(!(cs[3][i]&cs[3][j]))d++;
  return [cs[3].length,cs[5].length,cs[7].length,d];
}
assert.deepEqual([x,b,c,upper].map(obs),[[5,4,1,2],[6,6,1,2],[7,9,2,2],[8,11,3,3]]);

function apex(w){
  let n=w.length,r=Array(n+1).fill(0);
  for(let i=0;i<n;i++){for(let j=i+1;j<n;j++)r[i]|=1<<j; if(w[i]==="1")r[n]|=1<<i;else r[i]|=1<<n;}return r;
}
assert.equal(H(apex("100110")),25);
for(let a=2;a<=3;a++){
  const j=2*a+1,t=2**j-1;
  for(let l=j+1;l<=2*j;l++){
    const word=Array.from({length:l},(_,i)=>(i===0||i===a||i===l-a)?"1":"0").join("");
    assert.equal(H(apex(word)),1+2**(l-j-1)*(t-1));
  }
}
for(const [a,b,p] of [[2,1,5],[3,2,13],[8,7,113]])assert.equal(a*a+b*b,p);
assert.equal(7*73,2**9-1);

let board=[[0]], widths=[], strong57={}, checked=0;
for(let n=2;n<=8;n++){
  const nxt=new Map;
  for(const p of board)for(let z=0;z<(1<<(n-1));z++){
    let t=ext(p,z),h=H(t);
    if(h>57)continue;
    const c=canon(t);
    if(!nxt.has(c))nxt.set(c,t);
  }
  board=[...nxt.values()];
  widths.push(board.length);
  for(const t of board){
    if(H(t)!==57||!strong(t))continue;
    strong57[n]=(strong57[n]??0)+1;
    for(let m=1;m<(1<<n);m++){
      let v=restrict(t,idsOf(n,m));
      assert.ok(H(v)!==29||!strong(v));
      checked++;
    }
  }
}
assert.deepEqual(widths,[1,2,4,12,56,161,301]);
console.log({widths,strong57,checked,detour:[15,29,35,57,113]});
