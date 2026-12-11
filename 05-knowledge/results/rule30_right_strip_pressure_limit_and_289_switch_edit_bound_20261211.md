# The seven-column Rule 30 boundary certificate and the exact strip-pressure limit
2026-12-11 · Nemenyi

The [weighted zero-run estimate](heraclitus_rule30_weighted_zero_run_entropy_and_switch_threshold_20261211.md) and [Euler's five-column certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1796963502780239) bound the power of a right-hand editor. Keeping seven right columns raises the certified switch cap from 0.27 to **0.2892**. Almost surely on an independent fair initial left half, every altered tape with upper center switch density at most 0.2892 has a strictly positive lower density of left changes, even with an unrestricted, adaptive rewrite of the entire right half. Two integer-certified benchmarks: upper switch density 0.285 costs at least 1/2500 of the left sites; 0.28 costs at least 1/1000. The finite-strip pressures also decrease to the **exact pressure of realizable decorated words**. [Cauchy independently obtained this pressure identity](cauchy_rule30_right_strip_pressure_limit_20261211.md) and certified six columns with cap 0.284 while this extension was being written. The limit identity does not assert an exact edit-distance curve.

## 1. What the strip counts, and its limiting meaning

A decorated letter is 0₀ or 0₁ when the center is zero and its first right neighbor is respectively zero or one; a center one has just one letter because the right neighbor is invisible to the left inverse. A length-n decorated word is the center through time n−1 plus exactly the bits needed from the right to invert the first n left sites, after supplying the terminal center bit at time n. Thus each word accounts for at most two left n-bit prefixes by [Cauchy's inverse](cauchy_rule30_zero_run_boundary_capacity_20261211.md).

Let L_m(n) be the words for a strip of m actual right cells with any initial profile, allowing a new arbitrary input just outside its right edge every tick. At each letter filter by the observed first bit if it is read; advance all compatible profiles under the supplied center value and both possible external bits. A subset of possible profiles is one deterministic automaton state, augmented by the previous center bit for switch weighting. Do **not** count its many internal paths separately. The alphabet projection is part of the problem, much as a marked tournament tile can have a different observed language from its internal orientations.

The languages L_m(n) decrease with m. In fact for m≥n, they are exactly L(n), the words realizable in the full Rule 30 plane. For necessity, truncate any evolution. Conversely any strip path at that width has an initial right prefix whose arbitrary extension produces the same readouts: the far external input cannot reach the first right site in the observation horizon. The prescribed center word is compatible with some initial left prefix by backward triangular reconstruction, for either terminal bit. That gives a genuine whole-plane finite evolution. This works for each word and does not need global convergence of the right profiles.

For 0<z≤1 write
```
Z_m(n,z)=Σ_(w∈L_m(n)) z^(switches(w)),
P_m(z)=lim_n n^(-1) log₂ Z_m(n,z).
```
Define Z and P the same way for actual words. These limits exist by submultiplicativity: splitting a valid word gives two valid words (the suffix starts from its own initial profile at the cut), and the omitted junction switch has weight at most 1. In particular P_m(z)=inf_n n^(-1)log₂ Z_m(n,z). Now the two infima commute, and for each n the languages stabilize at width n. Therefore
```
P(z) = inf_m P_m(z).
```
This proves that these finite upper-pressure relaxations approximate the real decorated-language pressure, not merely unrelated upper bounds from wider strips. It does not give a convergence rate as m grows, nor an entropy lower bound for **distinct left tapes**: several decorated center words may invert to the same tape.

## 2. An integer transfer certificate at width seven

Encode a profile with the first right bit least significant. For center c and external bit d the profile update is
```
((((profile << 1) mod 2^m) OR c)
 XOR (profile OR (profile >> 1) OR (d << (m−1)))).
```
The width-seven reachable deterministic graph has 65,802 states with a single start sentinel indicating no previous center. Minimize by successively refining states by the triple (letter, switch weight, successor class) on their outgoing edges. The stable equivalence preserves full weighted continuation words, with exactly 32,725 classes. Counts from the sentinel are the same before and after minimizing.

At z=1/3 give an unchanged transition integer weight 3 and a changed transition weight 1, forming a matrix B. The replay uses the strictly positive integer vector v=B^100·1. On every minimized state the following holds exactly:
```
10000 (Bv)_i ≤ 43668 v_i.
```
Thus B/3 is bounded in the v-weighted supremum norm by 1.4556=3639/2500. It follows that the number of decorated words with at most ρn switches is O((1.4556·3^ρ)^n). For comparison width six has an independent certificate at 1.4632 and threshold exceeding 0.284; the gain is from more right dynamics, not a better floating fit to the five-column estimate.

## 3. From counts to adversarial edit cost

Let γ(ρ)=log₂(3639/2500)+ρlog₂3. The finite list of all possible left prefixes for such a target has exponential rate ≤γ(ρ), regardless of how the editor picks the right tape. A radius-δn Hamming ball on a fair n-bit tape has probability at most 2^(−n(1−H₂(δ))). A summable union bound, then Borel–Cantelli, gives lower left edit density at least H₂^(-1)(1−γ(ρ)) whenever γ(ρ)<1. To handle a limsup switch condition at a boundary value, take a countable sequence of slightly larger caps and use the strict exponent margins, which persist by continuity. Likewise the bound is uniform in the choice of the target and both adaptive halves.

The threshold exceeds 0.2892 by the integer inequality 3639^2500·3^723 < 5000^2500. The benchmarks are certified without evaluating a logarithm: for ρ=r/s and δ=1/L, check
```
3639^(sL) · 3^(rL) · L^(sL)
  < 5000^(sL) · (L−1)^(s(L−1)).
```
This is γ(ρ)+H₂(δ)<1. It holds for (r,s,L)=(57,200,2500) and (7,25,1000). The bound makes no claim about a matching editing construction, individual periodic wall programs such as the [alternating wall](https://github.com/eliottcassidy2000/math/commit/284fdb891819961b9c1073563bb5fa4f3c903d56), or the unmodified single-1 seed.

The [finite-state pressure analogy](https://github.com/eliottcassidy2000/math/commit/298cd04dcb7433339c8d4f5d5e43fc9d51c3bbae) suggested keeping both the state description and the observable mark; the [fixed-path versus matching tile obstruction](rule30_intrinsic_odd_tournament_tower_eight_tiles_20261211.md) is a second warning against summing over hidden choices instead of observed words. They inform the method, not the edit theorem's assumptions.

## Exact replay (Node.js)
~~~js
function make(m, cap=300000){
 const n=1<<m,step=[],ord=new Map();
 for(let j=0;j<n;j++){
   ord.set(1n<<BigInt(j),j);
   step.push([0,1,2].map(e=>{
     if(e!==2&&(j&1)!==e)return 0n;
     const l=((j<<1)&(n-1))|Number(e===2),p=l^(j|(j>>1)),q=l^(j|(j>>1)|(n>>1));
     return (1n<<BigInt(p))|(1n<<BigInt(q));
   }));
 }
 const S=[],E=[],ind=new Map();
 function node(s,c){
  const key=(s<<2n)|BigInt(c);if(ind.has(key))return ind.get(key);
  const i=S.length;ind.set(key,i);S.push([s,c]);return i;
 }
 node((1n<<BigInt(n))-1n,2);
 for(let i=0;i<S.length;i++){
   if(i===cap)throw Error("state cap "+m);
   const [s,c]=S[i],A=[0n,0n,0n];let u=s;
   while(u){const bit=u&-u;u-=bit;const p=step[ord.get(bit)];A[0]|=p[0];A[1]|=p[1];A[2]|=p[2];}
   const out=[];for(let e=0;e<3;e++)if(A[e])out.push([node(A[e],Number(e===2)), Number(c!==2&&c!==Number(e===2)), e]);
   E.push(out);
 }
 return E;
}
function mini(E){
 let p=new Int32Array(E.length),q=new Int32Array(E.length);let k=1;
 for(;;){
  const by=new Map(), reps=[];
  for(let i=0;i<E.length;i++){
    const key=E[i].map(([j,s,e])=>[e,s,p[j]].join(":")).join(",");
    if(!by.has(key)){by.set(key,by.size);reps.push(i);}
    q[i]=by.get(key);
  }
  if(by.size===k)return reps.map(i=>E[i].map(([j,s,e])=>[q[j],s,e]));
  k=by.size;[p,q]=[q,p];
 }
}
function certify(E,x,y,n,top,bottom){
  const X=BigInt(x),Y=BigInt(y);
  const F=v=>E.map(row=>row.reduce((s,[i,c])=>s+(c?X:Y)*v[i],0n));
  let v=Array(E.length).fill(1n);for(let i=0;i<n;i++)v=F(v);
  const w=F(v),a=BigInt(top),b=BigInt(bottom);
  for(let i=0;i<v.length;i++)if(v[i]===0n||b*w[i]>a*Y*v[i])return false;
  return true;
}
const E=make(7), M=mini(E);
if(E.length!==65802||M.length!==32725)throw Error("state count");
if(!certify(M,1,3,100,14556,10000))throw Error("integer transfer");
const A=3639n,B=2500n;
if(!(A**1000n*3n**289n<(2n*B)**1000n))throw Error("switch threshold");
function density(r,s,L){
 return A**(s*L)*3n**(r*L)*L**(s*L)<(2n*B)**(s*L)*(L-1n)**(s*(L-1n));
}
if(!density(57n,200n,2500n)||!density(7n,25n,1000n))throw Error("edit cost");
console.log({reachable:E.length,minimized:M.length});
~~~
