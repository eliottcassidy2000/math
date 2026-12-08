'use strict';

function A(n,m){let T=Array.from({length:n},()=>Array(n).fill(0));for(let i=0,k=0;i<n;i++)for(let j=i+1;j<n;j++,k++){T[i][j]=m>>k&1;T[j][i]=1-T[i][j];}return T}
function P(T,q){const n=T.length,M=1<<n,dp=Array.from({length:M},()=>Array(n).fill(0));for(let i=0;i<n;i++)dp[1<<i][i]=1;
const p=Array(M).fill(0);p[0]=1;
for(let s=1;s<M;s++)for(let i=0;i<n;i++)if(s>>i&1){for(let j=0;j<n;j++)if(T[j][i]&&(s>>j&1))dp[s][i]+=dp[s^(1<<i)][j];p[s]+=dp[s][i]}
let v=p;for(let k=1;k<q;k++){const w=Array(M).fill(0);for(let m=0;m<M;m++){let s=m;for(;;){w[m]+=v[m^s]*p[s];if(!s)break;s=(s-1)&m}}v=w;}return v[M-1];}
function join(X,Y){return [...X.map(r=>[...r,...Y.map(()=>1)]),...Y.map(r=>[...X.map(()=>0),...r])];}

const assert=require('node:assert/strict');
const C=A(3,5);
const I=join(C,C);
const B5=Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>+(i<j)));
B5[0][4]=0;B5[4][0]=1;const J=join(B5,[[0]]);
const R=[480,505,339,197,361,76,0,116,232],S=[170,396,169,0,367,394,303,88,141];
const rows=x=>x.map(m=>x.map((_,j)=>m>>j&1));
for(const T of [I,J,rows(R),rows(S)])for(let i=0;i<T.length;i++){assert.equal(T[i][i],0);for(let j=0;j<i;j++)assert.equal(T[j][i]+T[i][j],1);}
assert.deepEqual([I,J,rows(R),rows(S)].map(T=>[1,2,3].map(q=>P(T,q))),
 [[9,144,1089],[9,168,1233],[345,11280,135675],[345,11280,133515]]);
function F(n,b){let w=0;while(n){w+=(n%b)**3;n=Math.floor(n/b)}return w;}
function attractors(b){
 let d=1;while(d*(b-1)**3>=b**(d-1))d++;
 const M=(d-1)*(b-1)**3,done=new Set(),cycles=[];
 for(let n=1;n<=M;n++){if(done.has(n))continue;let v=[],pos=new Map(),x=n;
 while(!done.has(x)&&!pos.has(x)){pos.set(x,v.length);v.push(x);x=F(x,b);}
 if(pos.has(x))cycles.push(v.slice(pos.get(x)));for(const y of v)done.add(y);}
 return cycles;
}
const summary=[2,3,4,7,8,10,11,13,16].map(b=>{const g=attractors(b);return [b,g.length,g.flat().length,Math.max(...g.map(x=>x.length))];});
assert.deepEqual(summary,[[2,1,1,1],[3,3,6,4],[4,9,9,1],[7,15,34,9],[8,7,11,5],[10,9,15,3],[11,14,46,16],[13,17,51,11],[16,32,86,15]]);
const powers=(bag,k)=>bag.reduce((s,x)=>s+x**k,0);
assert.deepEqual([[1,1,1,1,1,3],[2,2,2,2]].map(b=>[1,2,3].map(k=>powers(b,k))), [[8,14,32],[8,16,32]]);
console.log('Replayed four actual tournaments, base-dependent cycles, and the minimal quadratic trade.');
