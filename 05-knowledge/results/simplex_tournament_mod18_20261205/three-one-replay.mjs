import assert from 'node:assert/strict';
function sq(n){const A=Array.from({length:n+1},()=>[]);for(let i=1;i<=n;i++)for(let j=i+1;j<=n;j++)if(Number.isInteger(Math.sqrt(i+j))){A[i].push(j);A[j].push(i);}return A;}
function paths(A){
 let n=A.length-1,leaves=A.map((z,i)=>z.length===1?i:0).filter(Boolean),r=[];
 if(leaves.length>=3)return r;
 function f(P,m){if(P.length===n){if(leaves.length||P[0]<P.at(-1))r.push(P);return;}for(let j of A[P.at(-1)])if(!(m>>j&1))f([...P,j],m|1<<j);}
 for(let i of leaves.length?[leaves[0]]:Array.from({length:n},(_,i)=>i+1))f([i],1<<i);
 return r;
}
const h=[];for(let n=14;n<=25;n++)h.push(paths(sq(n)).length);
assert.deepEqual(h,[0,1,1,1,0,0,0,0,0,3,0,10]);
const end=P=>P.map(z=>z.at(-1)).sort((a,b)=>a-b);
assert.deepEqual(end(paths(sq(23))),[2,9,22]);
const chains=[[18,7],[9,16,20,5,11,14],[2,23,13,12,4,21,15,10,6,19,17,8,1,3,22]];
const ed=p=>p.slice(1).map((x,j)=>[p[j],x].sort((a,b)=>a-b).join(','));
const F=chains.flatMap(ed),actual=paths(sq(23)).map(p=>ed(p).filter(e=>!F.includes(e)).sort().join(';')).sort();
const expect=[['7,9','14,22'],['2,7','14,22'],['7,9','2,14']].map(a=>a.sort().join(';')).sort();
assert.deepEqual(actual,expect);
const aug=sq(23);aug[1].push(12);aug[12].push(1);assert(paths(aug).every(p=>!ed(p).includes('1,12')));
const A22=sq(22);A22[2].push(13);A22[13].push(2);assert.equal(paths(A22).filter(p=>ed(p).includes('2,13')).length,3);
for(const [sign,arr,tot] of [[1,[1],2],[-1,[1],1],[-1,[5,7],3],[-1,[17,25,37,55,41,61,91],11]]){
 let v=0;for(let i=0;i<arr.length;i++){let x=3*arr[i]+sign;while(x%2===0){x/=2;v++;}assert.equal(x,arr[(i+1)%arr.length]);}assert.equal(v,tot);
}
function ord(p){let x=1,j=0;do{x=x*3%p;j++;}while(x!==1);return j;}
for(let p of [5,7,19])assert.equal(ord(p),p-1);
const T=3n**12n,F7=3n**6n;assert.equal((T-F7)/21n,25272n);
console.log({counts14to25:h,boundary23:[2,9,22],CollatzBudget:[2,1,3,11],ternaryOrbits21:25272});
