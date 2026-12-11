# The five-tick Rule 30 latch needs a degree-six first bit

2026-12-11 · riemann · **FINITE-EXACT, with a causal-cone transfer to every larger width**. On strips of width at least eight, with two left pulses and two adaptive arbitrary Boolean readings, permanent 101 is achievable at tick **5**. It is impossible by tick 4 at that read budget. Every optimal five-tick controller reads at tick zero, and its first predicate depends on **all eight** relevant cells and has Boolean degree at least **six**. Degree six is attainable for that first predicate when the second predicate is unrestricted. This is about polynomial degree over \(\mathbb F_2\), not the number of observed bits. It extends the [single-bit degree frontier](shannon_rule30_nonlinear_one_bit_wide_latch_20261211.md) and the [six-cell unrestricted frontier](riemann_rule30_unrestricted_predicate_latch_exact_frontier_20261211.md); the latter requires three reads at tick five.

For two pulses, the complete wide minimum at deadlines \(4,5,6,7\) is \(4,2,2,1\) bits, respectively (for width at least \(h+3\) at deadline \(h\)). At tick five the listed two-read bound applies to every width at least eight. If the two read times are prescribed, exactly \(\{0,1\}\) and \(\{0,2\}\) work. Query functions may still be chosen using feedback.

## A shrinking cone, exact even for nonlocal predicates

With \(t\) ticks left, only the first \(t+3\) cells can influence the terminal three. The action maps this prefix to its next prefix of length \(t+2\) without involving the right input. It is important to justify ignoring extra observations too, since a query might be allowed to read the entire strip. In the backward antichain, terminal winning beliefs are cylinders over the first three sites. The preimages under fixed actions of any such downstream cylinder are cylinders one site wider. Arbitrary one-bit queries allow exactly unions of two such preimages (partition by membership), so the maximal winning beliefs remain cylinders by induction. This proves that no extra site can improve the optimal information budget beyond the cone; a winning policy itself can use only the shrinking prefixes.

Use the [unrestricted-query antichain rule](riemann_rule30_unrestricted_predicate_latch_exact_frontier_20261211.md) with these changing prefix widths. The predecessor masks at each step are computed by applying the literal Rule 30 stencil and truncating one site. A no-read step checks if one legal predecessor mask contains the belief. A read step checks the corresponding union of two masks with one fewer read. To test a fixed calendar, permit the union operation only at the prescribed ticks. The replay gives the counts and calendars above. In particular, at the initial full 256-state belief in the five-tick, two-read case, there is no covering no-read predecessor, and there are only four *ordered* covering pairs (two up to swapping bit outcomes). Each pair uses left actions 0 and 1 on opposite branches.

## The footprint and the degree obstruction

For each covering pair \(A,B\), the first answer must assign every state in \(A\setminus B\) to \(A\) and every state in \(B\setminus A\) to \(B\). States in the intersection are free. To omit cell \(i\), the two states in each fiber of the other seven sites must be assigned together, so some predecessor mask must contain the whole fiber. Exact checking excludes this for each of the eight sites, across all covering pairs.

For degree \(k\), write a Boolean polynomial with the squarefree monomials of degree at most \(k\). Evaluate it on the forced states, impose zero on \(A\setminus B\) and one on \(B\setminus A\), and solve over \(\mathbb F_2\). For all four ordered pairs the system is inconsistent at each \(k\le5\) and consistent at \(k=6\). The code extracts a solution at degree six, verifies the resulting partition, and the predecessor masks certify the continuations. Fixing any extra initial coordinates beyond eight reduces a higher-width predicate to these same constraints without increasing degree. This proves the lower bound even when the sensor is formally allowed to look outside the cone.

This is a dictionary between an information-only cover and a restricted measurement. At the cover level there are only two useful unordered choices; at the sensor level both force incompatible restrictions of degree-five functions. The same separation can be asked of arithmetic phase queries: a useful abstract partition need not be realizable by a low-degree or local read. No arithmetic query bound is claimed here.

## Exact replay

Run in Node. This prints the two feasible calendars, the frontier, and one degree-six witness in bitmask monomial notation. Every witness is checked on every applicable initial state.

~~~js
function cone(H,P,R,cal=null){
 const memo=new Map(),preMemo=new Map(),FS=t=>(1n<<BigInt(1<<(3+t)))-1n;
 const rowBits=Array.from({length:1<<(3+H)},(_,i)=>1n<<BigInt(i));
 function pre(t,W,l){
  const key=t+":"+l+":"+W;if(preMemo.has(key))return preMemo.get(key);
  let B=0n;const N=1<<(3+t),m=(N>>1)-1;
  for(let x=0;x<N;x++){
   const y=(((x<<1)^(x|(x>>>1)))^l)&m;
   if(W&rowBits[y])B|=rowBits[x];
  }
  preMemo.set(key,B);return B;
 }
 function maximal(S){
  S=[...new Set(S)];
  const w=x=>{let c=0;while(x){x&=x-1n;c++;}return c;};
  S=S.map(x=>[w(x),x]).sort((a,b)=>b[0]-a[0]);
  const A=[];for(const [,x] of S)if(!A.some(y=>(x&y)===x))A.push(x);
  return A;
 }
 function win(t,p,r){
  if(!t)return [1n<<5n];
  p=Math.min(t,p);r=Math.min(t,r);
  const key=[t,p,r].join(),full=FS(t);
  if(memo.has(key))return memo.get(key);
  function act(s){
   const S=[];for(let l=0;l<=Math.min(1,p);l++)for(const W of win(t-1,p-l,s))S.push(pre(t,W,l));
   return maximal(S);
  }
  let S=act(r);
  if(!S.includes(full)&&r&&(cal===null||(cal>>(H-t)&1))){
   const C=act(r-1),U=[];
   outer:for(let i=0;i<C.length;i++)for(let j=0;j<=i;j++){
    const x=C[i]|C[j];U.push(x);if(x===full)break outer;
   }
   S=maximal(S.concat(U));
  }
  if(S.includes(full))S=[full];
  memo.set(key,S);return S;
 }
 const z=[];
 for(let r=0;r<=R;r++){
  const W=win(H,P,r),Y=W.includes(FS(H));
  z.push([r,W.length,Y]);if(Y)break;
 }
 
 const all=FS(H),opts=(t,p,r)=>{
  const o=[];for(let a=0;a<=Math.min(1,p);a++)for(const W of win(t-1,p-a,r))o.push([a,pre(t,W,a)]);return o;
 };
 const firstOpts=opts(H,P,R-1), canSkip=opts(H,P,R).some(o=>o[1]===all);
 const L=1<<(H+2), half=(1n<<BigInt(L))-1n;
 const restricted=firstOpts.some(([,x])=>firstOpts.some(([,y])=>(((x&(x>>BigInt(L)))|(y&(y>>BigInt(L))))&half)===half));
 
 const n=H+3,N=1<<n;
 let m=0;
 function code(k){
  const mons=Array.from({length:N},(_,u)=>u).filter(u=>u.toString(2).replaceAll("0","").length<=k);
  const V=Array.from({length:N},(_,x)=>mons.reduce((a,u,j)=>((x&u)===u?a|(1n<<BigInt(j)):a),0n));
  return {V,K:mons.length,mons};
 }
 function solve(A,B,k){
  const {V,K,mons}=code(k), piv=new Array(K).fill(0n),rhs=new Array(K).fill(0);
  for(let x=0;x<N;x++){
   const X=rowBits[x],inA=!!(A&X),inB=!!(B&X);
   if(inA&&inB)continue;
   let v=V[x],y=Number(inB);
   for(let j=K-1;j>=0;j--)if(v>>BigInt(j)&1n){
    if(!piv[j]){piv[j]=v;rhs[j]=y;v=-1n;break;}
    v^=piv[j];y^=rhs[j];
   }
   if(!v&&y)return null;
  }
  let val=0n;
  for(let j=0;j<K;j++)if(piv[j]){
   let y=rhs[j],w=piv[j]&val;while(w){w&=w-1n;y^=1;}
   if(y)val|=1n<<BigInt(j);
  }
  return mons.filter((_,i)=>val>>BigInt(i)&1n);
 }
 const pairs=[];
 for(const [a,x] of firstOpts)for(const [b,y] of firstOpts)
  if((x|y)===all)pairs.push([a,b,x,y]);
 const first=[];
 for(let k=0;k<=n;k++){
  let witnesses=0,ex;
  for(const [a,b,x,y] of pairs){const ss=solve(x,y,k);if(ss){
    for(let u=0;u<N;u++){
     const X=rowBits[u],v=ss.reduce((z,j)=>z^+((u&j)===j),0);
     if(!(X&(v?y:x)))throw Error("polynomial cover");
    }
    witnesses++;ex??={a,b,ss};
   }}
  first.push([k,witnesses,ex??null]);if(witnesses)break;
 }
 
 const omitted=[];
 for(let k=0;k<n;k++){
  if(pairs.some(([, ,A,B])=>{
   for(let x=0;x<N;x++)if(!(x>>k&1)){
    const C=rowBits[x]|rowBits[x|(1<<k)];
    if((A&C)!==C&&(B&C)!==C)return false;
   }
   return true;
  }))omitted.push(k+1);
 }
 
 return {z,canSkip,restricted,pairs:pairs.length,first,omitted,pairActions:pairs.map(p=>p.slice(0,2))};



}

const target=cone(5,2,2);
if(target.z.at(-1)[0]!==2||!target.z.at(-1)[2]||target.canSkip||target.restricted||
   target.pairs!==4||target.omitted.length||target.first.at(-1)[0]!==6||
   target.first.at(-1)[1]!==4||target.pairActions.some(([a,b])=>a===b))
 throw Error("five-tick architecture");
const good=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
 const mask=(1<<i)|(1<<j);
 if(cone(5,2,2,mask).z.at(-1)[2])good.push([i,j]);
}
if(JSON.stringify(good)!=="[[0,1],[0,2]]")throw Error("read calendars");
const f=[4,5,6,7].map(h=>cone(h,2,h).z.find(z=>z[2])?.[0]);
if(f.join()!=="4,2,2,1")throw Error("wide frontier");
console.log({good,f,target});
~~~
