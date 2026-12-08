'use strict';
const assert=require('node:assert/strict');
const A=([m,n])=>[2*m-n,m],B=([m,n])=>[2*m+n,m],C=([m,n])=>[m+2*n,n],G=[A,B,C],letters='ABC';
function layers(r){let S=[[[2,1],'']],all=[S];for(let d=1;d<=r;d++){S=S.flatMap(([v,w])=>G.map((f,i)=>[f(v),w+letters[i]]));all.push(S);}return all;}
function f(v,q){const mod=x=>(x%q+q)%q;const [x,y]=v.map(mod);let d=1,k=0;if(y%3){while(y*d%q!==1)d++;return "F"+mod(x*d);}
while(x*d%q!==1)d++;return "I"+mod(y*d);}

const S=layers(3).at(-1);
assert.deepEqual([3,9,27,81,243].map(q=>new Set(S.map(([v])=>f(v,q))).size),[4,12,21,25,27]);
const pairs=[];for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++){
const [[a,b],u]=S[i],[[c,d],v]=S[j];if((a*d-b*c)%27===0)pairs.push([u,v,a*d-b*c]);}
assert.deepEqual(pairs,[['AAA','CCC',-27],['AAC','CCA',27],['ABB','BBC',-81],['ABC','BBB',81],['BCA','CBB',-54],['BCB','CBA',54]]);
const hist=[0,0,0,0];for(const v of [...Array.from({length:27},(_,x)=>[x,1]),...Array.from({length:9},(_,x)=>[1,3*x])]){
 const [m,n]=v;const w=(2*m*n)*(m*m-n*n);let d=w%27===0?3:w%9===0?2:1;hist[d]++;
 for(let j=1;j<=3;j++){const q=3**j;assert.equal(new Set(G.map(F=>f(F(v),q))).size,d>=j?2:3);}
}
assert.deepEqual(hist,[0,24,8,4]);
const P=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)P.push([a,b]);const ne=P.map(x=>P.map((y,j)=>y.every(z=>!x.includes(z))?j:-1).filter(j=>j>=0));
let w=Array(10).fill(0);for(const a of ne[0])for(const b of ne[a])for(const c of ne[b])w[c]++;
assert.deepEqual(w.sort((a,b)=>a-b),[0,2,2,2,2,2,2,5,5,5]);
console.log('Depth-three collisions, the mod-27 sibling budget, and Petersen three-step walks checked.');
