'use strict';

const add=(a,b)=>a^b;
function mul(a,b){let q=0;while(b){if(b&1)q^=a;b>>=1;a<<=1;if(a&4)a^=7;}return q;}
const T=[1,2,3], P=T.flatMap(t=>[[1,t,0],[0,1,t],[t,0,1]]);
const det=(a,b,c)=>[[0,1,2],[1,2,0],[2,0,1],[2,1,0],[1,0,2],[0,2,1]].reduce((x,[i,j,k])=>x^mul(mul(a[i],b[j]),c[k]),0);
const L=[];
for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)for(let k=j+1;k<9;k++)if(!det(P[i],P[j],P[k]))L.push([i,j,k]);
const classes=L.map((ell,i)=>Math.min(i,...L.flatMap((m,j)=>m.every(v=>!ell.includes(v))?[j]:[])));
const tangent=P.flatMap((v,i)=>[0,1,2].filter(k=>k!==v.findIndex(z=>z)).map(k=>[i,[0,1,2].map(j=>+(k===j))]));
const A=L.map(ell=>tangent.map(([i,v])=>ell.includes(i)?det(...ell.map(k=>k===i?v:P[k])):0));
function rank(a){a=a.map(v=>v.slice());let r=0;for(let j=0;j<18&&r<a.length;j++){let i=r;while(i<a.length&&!a[i][j])i++;if(i===a.length)continue;
 [a[i],a[r]]=[a[r],a[i]];
 const u=[0,1,3,2][a[r][j]];
 for(let k=j;k<18;k++)a[r][k]=mul(a[r][k],u);
 for(let i=r+1;i<a.length;i++)if(a[i][j]){const t=a[i][j];for(let k=j;k<18;k++)a[i][k]^=mul(a[r][k],t);}
 r++;
}return r;}
const hist={};
for(let m=0;m<4096;m++){
 const removed=L.flatMap((_,i)=>m>>i&1?[i]:[]);const c=new Set(removed.map(i=>classes[i])).size;
 const want=10-removed.length+Math.min(2,c), have=rank(A.filter((_,i)=>!(m>>i&1)));
 if(want!==have)throw Error(JSON.stringify({m,want,have}));
 const name=removed.length+":"+have;hist[name]=(hist[name]||0)+1;
}
const result={lines:L.length,classes:[...new Set(classes)].map(c=>classes.filter(x=>x===c).length),twoOmissions:[hist["2:9"],hist["2:10"]],cases:4096};

console.log(JSON.stringify(result));
