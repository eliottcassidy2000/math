// node: exhaustive binary tests, plus exact standard-row witnesses.
function* partitions(n,a=[0],max=0){if(a.length===n){yield a;return}for(let j=0;j<=max+1;j++)yield* partitions(n,[...a,j],Math.max(max,j))}
function sizes(a){const b=[];for(const i of a)b[i]=(b[i]||0)+1;return b}
function rank(a){const h=[];let r=0;for(let v of a){while(v){const i=31-Math.clz32(v);if(h[i])v^=h[i];else{h[i]=v;r++;break}}}return r}
function score(P,F){return sizes(P).reduce((z,_,i)=>z+rank(F.filter((_,j)=>P[j]===i)),0)}
let comparisons=0,exact=0;
for(let n=2;n<=5;n++){
 const A=[...partitions(n)];
 for(const P of A)for(const Q of A){
  const fold=a=>sizes(a).sort((u,v)=>u-v).join();if(fold(P)!==fold(Q))continue;
  const M=sizes(Q).map(()=>sizes(P).map(()=>0));for(let i=0;i<n;i++)M[Q[i]][P[i]]++;
  const T=M.map(row=>Math.max(...row));let t=0;const o=T.map(x=>{const a=t;t+=x;return a});
  const N=M.map(row=>row.map(()=>0));const F=P.map((p,i)=>1<<(o[Q[i]]+N[Q[i]][p]++));
  const bound=n-t;if(score(P,F)-score(Q,F)!==bound)throw Error('witness');
  if(n<=4){let top=-Infinity;for(let z=0;z<7**n;z++){let v=z;const f=P.map(()=>{const a=1+v%7;v=Math.floor(v/7);return a});top=Math.max(top,score(P,f)-score(Q,f));comparisons++}if(top>bound||(t<=3&&top!==bound))throw Error('brute')}
  exact++;
 }
}
console.log({comparisons,exact});
