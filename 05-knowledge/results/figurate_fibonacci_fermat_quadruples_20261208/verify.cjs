'use strict';
function board(n,mask){const A=Array.from({length:n},()=>Array(n).fill(0));for(let i=0,k=0;i<n;i++)for(let j=i+1;j<n;j++,k++){A[i][j]=mask>>k&1;A[j][i]=1-A[i][j]}return A;}
function sides(A){const n=A.length,N=(1<<n)-1;let h=0,cycles=[];
 function go(s,last,path){if(s===N){h++;if(path[0]===0&&A[last][0])cycles.push(path.join(''));return}
 for(let i=0;i<n;i++)if(!(s>>i&1)&&A[last][i])go(s|(1<<i),i,[...path,i]);
 }
 for(let i=0;i<n;i++)go(1<<i,i,[i]);return {h,cycles};
}
const flip=(A,i,j)=>A.map((r,k)=>r.map((x,h)=>(i===k&&j===h)||(j===k&&i===h)?1-x:x));

const a=require('node:assert/strict');
const A=[[2],[0,6],[1,4],[0,1,2],[0,1,3],[0,1,2,3,4],[0,2,3,4,5]].map(r=>Array.from({length:7},(_,i)=>+(r.includes(i))));
const base=sides(A),L=flip(A,1,2),R=flip(A,2,3),J=flip(L,2,3);
a.deepEqual([A,L,R,J].map(T=>{const {h,cycles}=sides(T);return [h,7*cycles.length,h-7*cycles.length]}),[[55,21,34],[41,14,27],[59,28,31],[51,21,30]]);
a.deepEqual(sides(J).cycles.filter(c=>base.cycles.includes(c)),['0241653','0243165']);
const E=[],free=[];
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++){
 E.push([i,j]);
 if(!base.cycles.some(s=>(s+'0').includes(''+i+j)||(s+'0').includes(''+j+i)))free.push([i,j]);
}
a.equal(E.some(e=>sides(flip(A,...e)).h===51),false);
a.equal(free.length,9);
for(let u=0;u<1<<free.length;u++){let B=A;free.forEach(([i,j],k)=>{if(u>>k&1)B=flip(B,i,j)});a.equal(sides(B).h===51,false);}
const Q=Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>{
 if(i===j)return 0;
 if(i<3&&j<3)return +((j-i+3)%3===1);
 if(i<5&&j<5)return +(i<j);
 return +(i<5&&j===5||i===5&&j===6||i===6&&j<5);
}));
a.equal(sides(Q).h,51);a.equal(sides(Q).cycles.length,3);
function* perm(xs){if(!xs.length){yield [];return;}for(const x of xs)for(const p of perm(xs.filter(y=>y!==x)))yield [x,...p];}
let distance=21;
for(const p of perm([0,1,2,3,4,5,6]))distance=Math.min(distance,E.filter(([i,j])=>A[i][j]!==Q[p[i]][p[j]]).length);
a.equal(distance,3);
const t=m=>m*(m+1)/2;
a.deepEqual([1,2,6,10].map(t),[1,3,21,55]);a.deepEqual([1,2,5,90].map(t),[1,3,15,4095]);
for(const m of [3,4,8,12]){let a0=1;for(let i=0;i<m;i++)for(let j=i+2;j<m;j++)if(i!==0||j!==m-1)a0++;a.equal(a0,t(m-2));}
console.log('Verified the two-mark 55 to 51 repair, its cycle turnover, and the schedule addresses.');
