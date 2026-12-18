"use strict";
function maxClique(d,c,need=Infinity) {
  const n=(1<<d)-1, D=d*(d-1)/2;
  if(n>31)throw Error("bit cap");
  const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
  const pairs=(x,y)=>{let w=0,k=0;for(let i=0;i<d;i++)for(let j=i+1;j<d;j++,k++)if(((x>>i&1)&(y>>j&1))^((x>>j&1)&(y>>i&1)))w|=1<<k;return w;};
  const P=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>pairs(i+1,j+1)));
  const par=Array.from({length:1<<D},(_,u)=>pop(u)&1);
  let best=0,witness=null;
  function tryBasis(L) {
    const A=P.map(row=>row.reduce((v,x,j)=>L.some(y=>par[x&y])?v|(1<<j):v,0));
    const rec=(U,C)=>{if(C.length+pop(U)<=best)return;while(U){const b=U&-U;U^=b;const j=31-Math.clz32(b);rec(U&A[j],[...C,j+1]);if(C.length+pop(U)<=best)return;}if(C.length>best){best=C.length;witness={L,C};}};
    rec((1<<n)-1,[]);
  }
  // RREF over the coefficient space of alternating forms; enumerate subspaces once.
  function pivot(start,R){if(best>=need)return;if(R.length===c){tryBasis(R);return;}
    for(let i=start;i<=D-c+R.length;i++)pivot(i+1,[...R,1<<i]);}
  function basis(start,pivs){if(best>=need)return;if(pivs.length<c){for(let i=start;i<=D-c+pivs.length;i++)basis(i+1,[...pivs,i]);return;}
    const forb=pivs.reduce((s,j)=>s|(1<<j),0);
    function fill(i,L){if(best>=need)return;if(i===c){tryBasis(L);return;}const j=pivs[i],free=((1<<D)-1)&~((1<<(j+1))-1)&~forb;for(let x=free;;x=(x-1)&free){fill(i+1,[...L,x|(1<<j)]);if(!x)break;}}
    fill(0,[]);
  }
  basis(0,[]);return {d,c,best,witness};
}
const cases=[maxClique(3,2),maxClique(4,2),maxClique(4,3)];
if(cases.map(z=>z.best).join()!=="5,9,13")throw Error("alternating census");
console.log(cases);
