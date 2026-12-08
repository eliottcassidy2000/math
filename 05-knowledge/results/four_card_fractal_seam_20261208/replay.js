'use strict';
const assert=require('node:assert/strict');
function fixed(n,edges){let a=Array(n).fill(0);for(let [i,j] of edges)a[i]|=1<<j;return a;}
function trans(n){return Array.from({length:n},(_,i)=>((1<<n)-1)^((1<<(i+1))-1));}
function paths(a){const n=a.length,N=1<<n,E=new Float64Array(N*n),h=new Float64Array(N);h[0]=1;for(let s=1;s<N;s++){let k=s;while(k){const b=k&-k;k^=b;const j=31-Math.clz32(b),t=s^b;let m=t,v=t===0?1:0;while(m){const u=m&-m;m^=u;const i=31-Math.clz32(u);if(a[i]&b)v+=E[t*n+i];}E[s*n+j]=v;h[s]+=v;}}return h;}
function cover(a,q){const p=Array.from(paths(a),BigInt),N=p.length,out=[];let g=p.map((_,i)=>BigInt(i===0));out.push(g[N-1]);for(let j=1;j<=q;j++){let h=p.map(()=>0n);for(let s=0;s<N;s++){let t=s;while(true){h[s]+=p[t]*g[s^t];if(t===0)break;t=(t-1)&s;}}g=h;out.push(g[N-1]);}return out;}
function subst(base,blocks){let N=0;const arr=blocks.map(a=>{let start=N;N+=a.length;return start;});let out=Array(N).fill(0);for(let i=0;i<blocks.length;i++){for(let r=0;r<blocks[i].length;r++){let val=blocks[i][r]<<arr[i];for(let j=0;j<blocks.length;j++)if(base[i]>>j&1)val|=((1<<blocks[j].length)-1)<<arr[j];out[arr[i]+r]=val;}}return out;}
const tri=fixed(3,[[0,1],[1,2],[2,0]]);
const strong=subst(tri,[trans(2),[0],[0]]);
const cyclicTail=subst([2,0],[tri,[0]]);
const cards=[trans(4),cyclicTail,strong];
function allFilledH(base,blocks){const n=base.length, caps=blocks.map(x=>x.length), weights=blocks.map(a=>{const p=cover(a,a.length);let res=[];for(let i=0;i<p.length;i++){let y=0n,c=1n;for(let j=0;j<=i;j++){y+=(i-j)%2?-c*p[j]:c*p[j];c=c*BigInt(i-j)/BigInt(j+1);}res.push(y);}return res;});
const memo=new Map();function go(m,last){const ix=m.join(':')+','+last;if(memo.has(ix))return memo.get(ix);let out=m.every(x=>x>0)?m.reduce((z,x,i)=>z*weights[i][x],1n):0n;
for(let j=0;j<n;j++)if(m[j]<caps[j]&&(last===-1||base[last]>>j&1)){m[j]++;out+=go(m,j);m[j]--;}memo.set(ix,out);return out;}
return go(Array(n).fill(0),-1);
}

const mk=(base,slot,T)=>subst(base,Array.from({length:base.length},(_,j)=>j===slot?T:[0]));
function W(F,q,m){
const x=BigInt(q),p=BigInt(m);return x*((3n*x**p-(x+1n)**p-(x-1n)**p)*F[q]+((x+1n)**p-x**p)*F[q+1]+((x-1n)**p-x**p)*F[q-1]);}
for(const T of [[0],trans(2),tri,strong, fixed(5,[[0,1],[0,2],[0,3],[4,0],[1,2],[3,1],[1,4],[2,3],[2,4],[3,4]])]){
 const F=cover(T,5), G=F.map((z,i)=>z*BigInt(i)), B0=cover(mk(cyclicTail,3,T),4), B1=cover(mk(cyclicTail,0,T),4), B2=cover(mk(strong,0,T),4), B3=cover(mk(strong,2,T),4);
 for(let q=1;q<=4;q++){const j=BigInt(q);assert.equal(B0[q],(j**3n+2n*j)*F[q]);assert.equal(B1[q],j*W(F,q,1));assert.equal(B2[q],W(G,q,1));assert.equal(B3[q],W(F,q,2));assert.equal(B3[q]-B2[q],B1[q]-B0[q]);}
}
const expected=[1n,1388745n,428789169n];
for(let j=0;j<cards.length;j++){const a=cards[j],B=Array(4).fill(a);assert.equal(allFilledH(a,B),expected[j]);assert.equal(BigInt(paths(subst(a,B)).at(-1)),expected[j]);}
const t=trans(10);
assert.deepEqual([mk(cyclicTail,3,t),mk(cyclicTail,0,t),mk(strong,0,t),mk(strong,2,t)].map(a=>paths(a).at(-1)),[3,1025,2049,3071]);
console.log('Five response types, matched parallel steps and full order-16 substitutions checked.');
