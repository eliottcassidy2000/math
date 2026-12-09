'use strict';
const equal=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
const R=n=>Array.from({length:n},(_,i)=>i);
// Legacy merged labels: order by path count, distinguishing equal-count types.
const G=[[0,5,0],[1,4,1],[2,7,0],[3,4,1],[3,5,1],[3,6,1],[3,7,1],[3,8,1],[4,5,1],[4,6,0],[4,7,1],[5,6,0],[5,7,0],[5,8,1],[6,7,1],[6,9,0],[7,9,0],[8,9,0]];
const cc=Array(7).fill(0),weighted=Array(7).fill(0),pol=Array(7).fill(0),cap=Array(7).fill(0);
for(let x=0;x<1<<18;x++){
 let S=[],w=0;for(let i=0;i<18;i++)if(x>>i&1){S.push(G[i]);w+=G[i][2];}if(S.length!==9)continue;
 let D=R(10),deg=D.map(()=>0),c=10;const root=i=>i===D[i]?i:root(D[i]);
 for(const [i,j] of S){let a=root(i),b=root(j);if(a!==b){D[a]=b;c--;}deg[i]++;deg[j]++;}
 cc[c]++;weighted[c]+=2**w;
 if(c===1){pol[w]++;if(deg.every((g,i)=>g<=(i===0?3:4)))cap[w]++;}
}
equal(cc,[0,1584,14380,22753,9176,717,10]);
equal(weighted,[0,41096,485580,984800,496816,51856,832]);
equal(pol,[0,0,20,197,599,603,165]);equal(cap,[0,0,20,187,546,558,157]);
const ev=(p,t)=>p.reduce((s,a,i)=>s+a*t**i,0);
equal([ev(pol,2),ev(pol,-2),ev(cap,2),ev(cap,-2)],[41096,-648,38216,-488]);
for(const q of [3,7,11]){
 const Q=BigInt(q),sf=d=>d===0?1n:d===1?Q:Q**BigInt(d)-Q**BigInt(d-1);
 // Common scale q^(2n) clears q^(2*deg u+2*deg v).
 for(let n=1;n<10;n++){
  let even=0n,odd=0n,orphan=0n;
  for(let d=0;d<=n;d++)for(let v=0;v<=n-d;v++){
   const w=sf(d)*Q**BigInt(2*n-2*(d+v));
   if(d%2)odd+=w;else {even+=w;if(d+v===n)orphan+=w;}
  }
  equal(String(even-orphan),String(Q*odd));
  equal(String(orphan),String((Q**BigInt(2*Math.floor(n/2)+1)+1n)/(Q+1n)));
  // Remove the full divisor B=1 and the degree-one cofactor shell.
  equal(String(even-orphan-Q**BigInt(2*n)),String(Q*(odd-Q**BigInt(2*n-1))));
 }
}
console.log('18-edge support, ternary tree weights, and exact finite cofactor boundary verified.');
