
const a=3,m=3**a,r=(m-1)/2,dirs=[],lines=[];
const dig=i=>Array.from({length:a},(_,j)=>Math.floor(i/3**j)%3);
const v=Array.from({length:m},(_,i)=>dig(i));
const add=(i,j,k)=>v[i].reduce((x,t,h)=>x+((t+k*v[j][h])%3)*3**h,0);
for(let d=1;d<m;d++)if(v[d].find(x=>x)!==2){
 dirs.push(d);let seen=new Set(),cls=[];
 for(let i=0;i<m;i++)if(!seen.has(i)){const B=[i,add(i,d,1),add(i,d,2)];B.forEach(x=>seen.add(x));cls.push(B.reduce((x,y)=>x|(1<<y),0));}lines.push(cls);
}
if(dirs.length!==13||lines.some(x=>x.length!==9))throw Error('affine lines');
const wt=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const out=x=>lines.reduce((n,L)=>n+L.reduce((s,e)=>s+(wt(x&e)&1),0),0);
let minOther=m*m,tested=0;
function check(x){if(!x)return;const w=wt(x),n=out(x);if(w===1?n!==r:n<=r)throw Error([x,n,w]);if(w>1)minOther=Math.min(minOther,n);tested++;}
function visit(x,j,b){if(!b){check(x);return}for(let i=j;i<=m-b;i++)visit(x|1<<i,i+1,b-1);}
for(let w=1;w<=4;w++)visit(0,0,w);
let seed=123;for(let i=0;i<30000;i++){seed=(Math.imul(1664525,seed)+1013904223)>>>0;check(seed&((1<<m)-1));}
console.log({r,dirs:dirs.length,tested,minOther});

const X={"comb":[7,11,19,35,13,21,37,25,41,49,14,22,38,26,42,50,28,44,52,56],"rp":[35,26,38,21,44,11,56,22,49,13],"seeds":{"1":[7,56],"2":[7,25,42,52],"3":[7,7,25,42,52,56],"4":[7,11,21,41,38,50,28,56],"5":[7,7,11,21,41,38,50,28,56,56]},"out":{"6":[7,56],"7":[7,7,56,56],"8":[7,19,41,42,28,52],"9":[7,7,19,41,42,28,52,56],"10":[],"11":[7,56],"13":[7,11,49,50,28,44],"15":[35,26,38,21,44,11,56,22,49,13]}};
for(let k=1;k<=15;k++)if(k!==12&&k!==14){const A=k<=5?X.seeds[k]:(k<10?X.rp:X.comb).concat(X.out[k]);if(A.length!==2*k||Array.from({length:6},(_,i)=>A.reduce((s,b)=>s+(b>>i&1),0)).some(d=>d!==k))throw Error("degree");let min=99;for(let s=1;s<64;s++)min=Math.min(min,wt(s)+A.reduce((n,b)=>n+(wt(b&s)&1),0));if(min!==k+1)throw Error("distance");console.log(k,A.length,min);}
