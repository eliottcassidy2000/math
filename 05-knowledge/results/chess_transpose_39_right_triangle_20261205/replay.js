// node replay.js
const assert=require('node:assert/strict');

const mask=(n,i,j)=>[i,n+j,2*n+i+j,4*n-1+(i-j+n-1)].reduce((x,k)=>x|(1n<<BigInt(k)),0n);
const rank=v=>{const base=new Map;for(let x of v){while(x){const k=x.toString(2).length;const r=base.get(k);if(!r){base.set(k,x);break}x^=r}}return base.size};
function verify(n){
const A=[],S=[];for(let i=0;i<n;i++)for(let j=0;j<n;j++){
 const w=mask(n,i,j);A.push(w);if(i<j)S.push(w^mask(n,j,i));
}
return [n,rank(A),rank(S)];
}
const hist=[0,0,0];for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)hist[Math.floor(Math.log2(i^j))]++;

let masks=[];
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)masks.push(mask(8,i,j));
const MS=(1n<<16n)-1n,MA=((1n<<31n)-1n)^MS,MD=((1n<<46n)-1n)^((1n<<31n)-1n);
const Q=[MS,MS|MA,MS|MD,MS|MA|MD].map(k=>rank(masks.map(v=>v&k)));

assert.deepEqual(hist,[4,8,16]);
for(let n=3;n<=20;n++)assert.deepEqual(verify(n),[n,6*n-9,2*n-3]);
assert.deepEqual(Q,[13,22,18,25]);
const X=[];
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){
 let v=mask(8,i,j),p=[[0,4],[0,5],[1,5]].findIndex(([a,b])=>i===a&&j===b);
 if(p>=0)v|=1n<<BigInt(46+p);X.push(v);
}
assert.equal(rank(X),28);
const paths=[[0],[9,19,2,12,29,23,6],[18,1],[27,10,4,14,31],[36],[45,30,47,37,20,3,13,7,22,28,11,5,15,21,38,55],[54,39],[63,46]];
const tr=v=>(v&7)*8+(v>>3);
const kn=(p,q)=>Math.abs((p>>3)-(q>>3))*Math.abs((p&7)-(q&7))===2;
const F=paths.map(w=>[...w.slice(1).reverse(),...w.map(tr)]);
assert.equal(new Set(F.flat()).size,64);
assert.equal(F.reduce((s,p)=>s+p.length-1,0),56);
for(const p of F)for(let j=1;j<p.length;j++)assert(kn(p[j],p[j-1]));
console.log('Verified the binary decomposition, triangular probes, dyadic flanks, and symmetric knight forest.');
