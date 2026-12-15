const assert=(v,m)=>{if(!v)throw Error(m)};
const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&64)a^=67;}return z;};
const pow=(a,n)=>{let b=1;while(n){if(n&1)b=mul(b,a);n>>=1;a=mul(a,a);}return b;};
for(let i=1;i<64;i++)assert(pow(i,63)===1,"field");
const gf2Span=B=>B.reduce((S,b)=>[...S,...S.map(x=>x^b)],[0]);
function degree(S){const b=S.find(x=>x);if(!b)return 1;const u=pow(b,62),R=S.map(x=>mul(u,x));return [1,2,3,6].find(d=>R.every(x=>pow(x,2**d)===x));}
const lcm=(a,b)=>[1,2,3,6].find(x=>x%a===0&&x%b===0);
const alpha=Array.from({length:64},(_,i)=>i).find(x=>x>1&&pow(x,4)===x);
const beta=Array.from({length:64},(_,i)=>i).find(x=>x>1&&pow(x,8)===x);
const list=new Map();for(let a=1;a<64;a++)for(let b=a+1;b<64;b++)for(let c=b+1;c<64;c++){if(c===(a^b))continue;const V=gf2Span([a,b,c]).sort((x,y)=>x-y);list.set(V.join(","),[a,b,c]);}
let max=0,all=0,examples=0;const hist={};
for(const B of list.values()){const D=degree(gf2Span(B));const hs=[];for(let m=1;m<8;m++){const H=gf2Span(B).filter((_,i)=>((i&m).toString(2).replace(/0/g,"").length&1)===0);const d=degree(H);if(d<D)hs.push(d);}
for(let i=0;i<hs.length;i++)for(let j=i+1;j<hs.length;j++)assert(lcm(hs[i],hs[j])===D,"join");max=Math.max(max,hs.length);all++;hist[hs.length]=(hist[hs.length]??0)+1;if(hs.includes(2)&&hs.includes(3))examples++;}
assert(all===1395&&max===2&&examples>0,"enumeration");
assert(degree([0,1,alpha,1^alpha])===2&&degree([0,1,beta,1^beta])===3&&degree(gf2Span([1,alpha,beta]))===6,"explicit pair");
console.log({all,max,hist,examples,alpha,beta});
