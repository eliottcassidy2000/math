function A(x){if(!x)throw Error("assertion")}
const C=(n,k)=>k===2?n*(n-1)/2:0;
const V=Array.from({length:50},(_,x)=>[Math.floor(x/25),Math.floor(x%25/5),x%5]);
function adj(x,y){let [s,i,a]=V[x],[t,j,b]=V[y];if(s===t)return i===j&&[s+1,4-s].includes((a-b+5)%5);if(s>t)return adj(y,x);return (b-a-i*j+25)%5===0}
const n=V.map((_,i)=>V.map((_,j)=>j).filter(j=>adj(i,j)));
A(n.every(a=>a.length===7));
for(let i=0;i<50;i++)for(let j=i+1;j<50;j++)A(n[i].filter(x=>n[j].includes(x)).length===+!adj(i,j));
const u=0,v=n[u][0],R=n[u].filter(x=>x!==v),S=n[v].filter(x=>x!==u),m=6;
const X=R.flatMap(a=>S.map(b=>n[a].find(x=>n[b].includes(x))));
A(new Set(X).size===36);
let hist={},sets=0;
function visit(P,v){
 if(P.length===m){sets++;let D=0,e=0;
 for(let i=0;i<m;i++)for(let j=0;j<i;j++){
 const a=P[i],b=P[j];D+=+(Math.floor(a/m)!==Math.floor(b/m)&&a%m!==b%m);e+=+adj(X[a],X[b]);}
 const value=2*(D+e);hist[value]=(hist[value]??0)+1;return}
 for(let j=v;j<=36-(m-P.length);j++)visit([...P,j],j+1);
}
visit([],0);A(sets===1947792&&hist[0]===12&&hist[8]===360&&Object.keys(hist).every(d=>+d===0||+d>=8));
emit({sets,zero:hist[0],minimumPositive:8,minimizers:hist[8]});

function emit(x){console.log(JSON.stringify(x));}
