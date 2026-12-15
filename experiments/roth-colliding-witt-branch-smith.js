// Brute force independently imposed shift and graph conditions for small S.
const assert = require('node:assert/strict');
const v=(p,n)=>{if(!n)return Infinity;let s=0;while(n%p===0){n/=p;s++}return s};
const choose=(n,r)=>{let c=1n;for(let j=1;j<=r;j++)c=c*BigInt(n-j+1)/BigInt(j);return c};
const mod=(x,q)=>((x%q)+q)%q;
function replay(p,k,D,M,e) {
  const Q=p**k, q=BigInt(Q), a=BigInt(p**e);
  const ws=Array.from({length:D+1},(_,j)=>Math.max(0,k-1-Math.min(v(p,j),v(p,D-j))));
  // Finite moduli are bounded here. Test both formal shifts against every monomial.
  const allowed=ws.map((_,j)=>Array.from({length:Q},(_,c)=>c).filter(c=>
    [j,D-j].every(n=>Array.from({length:n},(_,r)=>r+1)
      .every(r=>(BigInt(c)*choose(n,r)*BigInt(p)**BigInt(r))%q===0n))));
  allowed.forEach((ls,j)=>assert.deepEqual(ls,Array.from({length:p**(k-ws[j])},(_,n)=>n*p**ws[j])));
  let tally=Array(k+1).fill(0), separate=0, data=Array(D+1), enumeration=0;
  function visit(j){
    if(j<=D){for(const b of allowed[j]){data[j]=b;visit(j+1)}return}
    enumeration++;
    const order=(x,m)=>Array.from({length:m},(_,r)=>data.reduce((s,c,h)=>h<r?s:s+BigInt(c)*choose(h,r)*x**BigInt(h-r),0n)).every(c=>c%q===0n);
    assert.equal(order(0n,M-1)&&order(a,1),order(0n,M-1));
    if(order(0n,M-1))separate++;
    const reduced=Array.from(data,BigInt);
    for(let h=D;h>=M;h--){reduced[h-1]+=a*reduced[h];reduced[h]=0n}
    if(reduced.slice(0,M).every(c=>mod(c,q)===0n)){
      for(let i=0;i<=k;i++)if(data.every(c=>c%(p**i)===0))tally[i]++;
    }
  }
  visit(0);
  assert.equal(separate,allowed.slice(M-1).reduce((s,cs)=>s*cs.length,1));
  for(let i=0;i<=k;i++){
    let gain=0,eta=k;
    for(let j=M-1;j<=D;j++){
      const m=Math.max(i,ws[j]); gain+=k-m;
      eta=Math.min(eta,m+e*(j-M+1));
    }
    assert.equal(tally[i],p**(gain-k+eta),[p,k,D,M,e,i]);
  }
  return enumeration;
}
let cases=0,polynomials=0;
for (const [p,k,Dmax] of [[2,2,5],[2,3,5],[2,4,4],[3,2,4],[3,3,3],[5,2,3]])
for(let D=2;D<=Dmax;D++)for(let M=2;M<=D;M++)for(let e=1;e<=k;e++){polynomials+=replay(p,k,D,M,e);cases++}
console.log(JSON.stringify({cases,polynomials}));
