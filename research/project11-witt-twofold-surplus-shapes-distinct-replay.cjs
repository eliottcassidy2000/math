const assert=require('node:assert/strict');
const key=L=>L.slice().sort((a,b)=>a-b).join(',');
const irr=[0,3,7,11,19,37,67,131,283];
function mul(x,y,b){let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&(1<<b))x^=irr[b];}return z;}
function all(n){let M=new Map();for(let x=1;x<1<<n;x++)for(let y=x+1;y<1<<n;y++){let L=[x,y,x^y];M.set(key(L),L);}return [...M.values()];}
function graph(n,t){
 const b=n-2,B=[];
 for(let a=0;a<1<<b;a++)for(let u=0;u<t;u++)
  B.push([1,2,3].map(x=>x|((mul(a,x,b)^((x&2)?u:0))<<2)));
 return B;
}
const swap=x=>((x&1)<<2)|((x&4)>>2)|(x&26);
const C=graph(5,1).map(L=>L.map(swap)).concat([[1,8,9],[1,16,17],[1,24,25]]);
const T=(v,cols)=>cols.reduce((s,c,i)=>s^(((v>>i)&1)?c:0),0);
const mats=[[1,24,29,21,30],[2,24,29,21,30]];
const seeds=mats.map(cols=>{
 assert.equal(new Set(Array.from({length:32},(_,v)=>T(v,cols))).size,32);
 return C.concat(C.map(L=>L.map(v=>T(v,cols))));
});
const fano=all(3).filter(L=>key(L)!=='1,2,3');
function construct(n,shape) {
 const last=shape===2?3:5;
 if(n===last)return shape===2?fano:seeds[shape];
 return graph(n,2).concat(construct(n-2,shape).map(L=>L.map(x=>x<<2)));
}
for(const n of [3,5,7,9])for(const shape of (n===3?[2]:[0,1,2])){
 const B=construct(n,shape), cnt=Array(1<<n).fill(0);
 assert.equal(B.length,new Set(B.map(key)).size);
 assert.equal(B.length,2*((1<<n)+1)/3);
 for(const L of B){assert.equal(L[0]^L[1]^L[2],0);for(const x of L)cnt[x]++;}
 assert(Math.min(...cnt.slice(1))===2);
 const ex=cnt.flatMap((v,i)=>i&&v>2?[[i,v-2]]:[]);
 assert.equal(ex.map(x=>x[1]).join(','),['4','2,2','1,1,1,1'][shape]);
 if(shape===2)assert.equal(ex.reduce((s,x)=>s^x[0],0),0);
 console.log({n,shape,blocks:B.length,ex});
}
