# Middle-out Gilbreath: common-core veto and exact completion counts
2026-12-13. Finite-cap theorem, not an all-depth Gilbreath proof.

This starts from [Euler's cut atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/3c339a07f5077d0805ba841336bb4e11ed93fc5a), [the exact named veto](https://github.com/eliottcassidy2000/abstract-structures/commit/a47d0eea20ba2c6e700fb70428e57f543d62fb37), and [Kaczynski's one Lucas band](https://github.com/eliottcassidy2000/math/commit/c8275767cd0f4728c4504ca8832efb25c0b3f489). The added compression turns Euler's quadratic cut graph into a linear completion count when the band has a common core; it also gives a named one-read sufficient certificate.

## Exact quotient
In a cap-three cone of width n let a be the single source interval length, m=n-a, and z_i indicate that top symbol i is extreme (0 or 3). Intervals are [j,j+a-1] for bit submasks j of m. If a>m their entire intersection is the core [m,a-1]. One known nonextreme in this core kills the high bit independently of all other marks. If the core is all extreme, read from the core toward both ends. Let L be one plus the last zero in the left wing [0,m-1] (or 0), and U the first zero in the right wing [a,n-1] minus a (or m). The exact apex high bit is zero if L>U; otherwise it is P_m(U) XOR P_m(L-1), where P_m(t) is the parity of the number of submasks of m at most t. Indeed a source's left wing begins at j and its right wing ends before a+j, so that it survives precisely for L<=j<=U. This also covers m=0 and the odd-apex AND case.

For m>0 and a nonnegative t, let k be the greatest submask of m at most t. The zero-based rank of k is obtained by compressing its bits to the occupied digits of m. Hence P_m(t)=1 exactly when the lowest occupied digit of m is zero in k. A most-significant-bit scan finds this predecessor in O(log n) bit steps. In the 42-site prime certificate the core is exactly slots 6 through 35 (zero based); e.g. *any* single known nonextreme there proves cold. If none is known, selected starts 0,2,4,6 use the two-cut test. This calculation makes no additional claim about the marks in that particular tape.

## Free completions in linear arithmetic
Fix the top parity tape and specify each extreme mark as 0, 1, or free. The two marks per parity correspond to the two actual cap-three heights of that parity. For each L let A(L) count left-wing completions with that last zero (force that zero and every later left mark to 1, other slots free as permitted); analogously B(U) counts right-wing completions with that first zero. Compute the arrays by directional scans. The core all-one completion is unique if allowed, impossible otherwise. The exact number of whole-board completions with high bit one is

    sum_U B(U) sum_(L<=U, P_m(L-1) != P_m(U)) A(L).

Scan U in order with two running sums of A indexed by prefix parity. This is O(n) integer arithmetic operations, not linear bit complexity for arbitrary-large counts. With Booleans in place of counts it answers existence and one counterexample can be reconstructed by saving a contributing L. The same calculation works with independent per-slot weights by replacing cardinalities with products/sums of weights, including the core's all-one weight. It does not posit independence of prime gaps. In the non-common-core regime Euler's cut graph or interval-signature cancellation still applies. Cap entry for all actual prime cones remains open, as does Gilbreath's conjecture.

## Replay
The fixed-parity tests use the Newton bit tape binom(i,a-1) mod 2. The apex reference directly computes integer absolute differences for every allowed completion. Tested 38,133 partial words through n=8.
```js
function counts(a,z) {
  const n=z.length, m=n-a;
  if(a<=m || m<0) throw Error("not a shared-core band");
  if(z.slice(m,a).includes(0)) return 0n;
  const L=Array(m+1).fill(0n), U=Array(m+1).fill(0n);
  let f=0, last=-1;
  for(let i=0;i<m;i++){if(z[i]===0)last=i;}
  for(let i=0;i<m;i++){
    if(i>=last && z[i]!==1) L[i+1]=1n<<BigInt(f);
    if(z[i]===-1) f++;
  }
  L[0]=BigInt(last<0);
  f=0; let first=m;
  for(let k=m-1;k>=0;k--)if(z[a+k]===0)first=k;
  for(let k=m-1;k>=0;k--){
    if(k<=first && z[a+k]!==1) U[k]=1n<<BigInt(f);
    if(z[a+k]===-1) f++;
  }
  U[m]=BigInt(first===m);
  let c=0, acc=[0n,0n], out=0n;
  for(let t=0;t<=m;t++){
    acc[c]+=L[t]; // c=P(t-1)
    c^=+((t&m)===t);
    out+=U[t]*acc[1-c];
  }
  return out;
}
function apex(t){
  while(t.length>1)t=t.slice(1).map((v,i)=>Math.abs(v-t[i]));
  return t[0];
}
function step(t){return t.slice(1).map((v,i)=>v^t[i])}
function check(){
 let tests=0;
 for(let n=2;n<=8;n++)for(let a=(n>>1)+1;a<=n;a++){
   const p=Array.from({length:n},(_,i)=>+((i&(a-1))===a-1));
   let pp=p; for(let r=1;r<a;r++)pp=step(pp);
   if(!pp.every(x=>x===1))throw Error("parity construct");
   for(let mask=0;mask<3**n;mask++){
     let t=mask; const z=p.map(()=>{let k=t%3-1;t=Math.floor(t/3);return k;});
     const ix=z.flatMap((v,i)=>v===-1?[i]:[]);
     let brute=0n;
     for(let b=0;b<2**ix.length;b++){
       const w=z.slice();ix.forEach((i,j)=>w[i]=b>>j&1);
       brute+=BigInt(apex(w.map((v,i)=>p[i]?v?3:1:v?0:2))>=2);
     }
     if(brute!==counts(a,z))throw Error(JSON.stringify({n,a,z}));
     tests++;
   }
 }
 console.log(tests);
}
check();
```
