"use strict";
const assert=require("node:assert/strict");
const mod=(n,p)=>(n%p+p)%p;
function cnt(p,twist){
 let a=1;
 for(let x=0;x<p;x++)for(let y=0;y<p;y++)
  if(mod(y*y+y-(twist?x*x*x-363*x+6322:x*x*x-x*x),p)===0)a++;
 return a;
}
function chi(p){
 if(p===3||p===11)return 0;
 if(p===2)return 1;
 return Array.from({length:p},(_,a)=>a).some(a=>a*a%p===33%p)?1:-1;
}
const P=[2,3,5,7,11,13,17,31,53,71];
const trace=P.map(p=>[p,p+1-cnt(p,false),p+1-cnt(p,true),chi(p)]);
for(const [p,a,b,c] of trace)if(p!==3&&p!==11)assert.equal(b,c*a);
assert.deepEqual(trace[0],[2,-2,-2,1]);
const N=80,C=Array(N).fill(0);C[1]=1;
for(let k=1;k<N;k++)for(let i=0;i<(k%11===0?4:2);i++)
 for(let j=N-1;j>=k;j--)C[j]-=C[j-k];
const sig=n=>Array.from({length:n},(_,j)=>j+1).filter(i=>n%i===0&&i%11!==0).reduce((x,y)=>x+y,0);
for(let n=1;n<N;n++)assert.equal(mod(C[n]-sig(n),5),0);
assert.equal(C[11],1);
const H=[1,C[31]], S=[0,1];
for(let n=2;n<=20;n++){H.push(mod(2*H.at(-1)-H.at(-2),5));S.push(S.at(-1)+S.at(-2));}
for(let j=1;j<=20;j++)assert.equal(mod(3**(j-1)*H[j-1]-S[j],5),0);
for(const [a,b] of [[1,1],[2,4],[6,8],[10,10]]){
 const t=a*(a+1)/2;assert.equal(t,S[b]);
 assert.equal(mod(H.slice(0,a).reduce((x,y)=>x+y,0),5),mod(t,5));
}
assert.equal(2*2+1,5);
assert.equal(2**2-1,3);assert.equal(2*2*1,4);
assert.equal((-2)*(-1/2)*1,1);
assert.equal((-2)*(-1/2)*(-1),-1);
console.log({traces:trace,sequence:[1,3,21,55].map(n=>[n,C[n]]),fibonacciHeckeIndices:[1,4,8,10].map(n=>mod(H[n-1],5))});

const coeff=Array(56).fill(0);
for(let x=-15;x<=15;x++)for(let y=-15;y<=15;y++){
 const n=x*x+x*y+3*y*y;if(n<56)coeff[n]++;
}
const theta=coeff.map((_,n)=>coeff.slice(0,n+1).reduce((s,r,k)=>s+r*coeff[n-k],0));
for(let n=1;n<56;n++)assert.equal(5*theta[n],12*sig(n)+8*C[n]);
assert.deepEqual([1,3,21,55].map(n=>theta[n]),[4,8,80,16]);
const leg=(a,p)=>Array.from({length:p-1},(_,i)=>i+1).some(x=>mod(x*x-a,p)===0)?1:-1;
function twistData(D){
 let N=11,w=1;
 if(D%11===0){N*=11;}
 else w*=leg(D,11);
 for(const p of [3,5,7])if(D%p===0){N*=p*p;w*=leg(-1,p);}
 return [D,N,w];
}
assert.deepEqual([1,-3,21,-55,33].map(twistData),[[1,11,1],[-3,99,1],[21,4851,-1],[-55,3025,1],[33,1089,-1]]);
console.log({PalomarLatticeShells:[1,3,21,55].map(n=>theta[n]),twists:[1,-3,21,-55,33].map(twistData)});
