"use strict";
const ck=(x,m)=>{if(!x)throw Error(m)};
const F6=(1n<<64n)+1n,d=274177n,q=67280421310721n;
ck(d*q===F6,"product");
for(const v of [d,q]){for(let k=2n;k*k<=v;k++)ck(v%k!==0n,"primality");ck((1n<<64n)%v===v-1n,"minus return");}
function apex(n,S){const D=new Set(S);let end=BigInt(D.has(0))+BigInt(!D.has(n-1)),touch=0n,mid=0n;
for(let i=0;i<n;i++)if(!D.has(i))for(const j of D)if(i+1===j)touch++;else if(i>j)mid+=1n<<BigInt(i-j-1);
return [end,touch,mid];}
const counts=apex(19,[0,4,5,7,11,13,14]);ck(counts.reduce((a,b)=>a+b,0n)===d,"small factor witness");
function order2(p){let a=2%p,i=1;while(a!==1){a=(a*2)%p;i++}return i}
ck(order2(19)===18&&order2(37)===36&&order2(9)===6,"clocks");
function fermat(k,p){let a=2;for(let i=0;i<k;i++)a=a*a%p;return (a+1)%p}
const ledger=[19,37].map(p=>Array.from({length:6},(_,i)=>fermat(i+2,p)));
ck(ledger.every(A=>new Set(A).size===6&&A.every(Boolean)),"nonzero stages");
console.log({F6:[String(d),String(q)],smallFactorTerms:counts.map(String),sixPhaseClocks:ledger});
