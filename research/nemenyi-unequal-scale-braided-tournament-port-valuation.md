# Counting marked full-twist orbits before and after fusing tournament ports

The [archived pressure pentagon](https://github.com/eliottcassidy2000/math/blob/d2e9a3d16322a92b20925a93ad63de4401e46233/research/nemenyi-mac-lane-global-pressure-monodromy.md) and the [registered tiling product](https://github.com/eliottcassidy2000/math/blob/ab014b69067e413f5c763086cc79a491d05b814c/05-knowledge/results/ramanujan_two_tiling_matrix_product_intrinsic_tournament_frame_20261212.md) distinguish ordered ports from their product. The [common-scale full twist](https://github.com/eliottcassidy2000/math/blob/b23c232c1de02cd5897dae28da381693db68d1f8/research/nemenyi-braid-full-twist-tournament-port-index.md) and [unequal-scale pointwise law](https://github.com/eliottcassidy2000/abstract-structures/blob/b932899820250db8d8379a5f0d64fb8f2bd2d538/research/nemenyi-full-twist-unequal-scale-marked-defect.md) compute individual returns. Here we count the **whole endpoint fiber** and find an associative summary that preserves this census even when individual return periods cannot be read. The model is integral affine transport along a named path of a tournament; it does not require an identification with all geometric Neményi periods.

## The marked census

Fix units q_i in Z_p and affine maps x ↦ q_i x+u_i, in composition order i=1,…,n. Let the endpoint be x ↦ Qx+T. Assume Q≡1 mod p for odd p, or Q≡1 mod 4 for p=2. Write
```
w_i = product of q_j for j<i;     Q = product of all q_i
T = sum_i w_i u_i;              b = Q−1
B = v_p(b);                    A = min_i v_p(q_i−1).
```
Use v_p(0)=∞. For every precision N≥1 and every 0≤r≤N, the number C_N(r) of named tuples modulo p^N with drift divisible by p^r in every coordinate is
```
C_N(r) = 0                                 if v_p(T)+A < min(B,r);
       = p^((n−1)(N−max(0,r−B)))             otherwise.
```
For B=∞ interpret max(0,r−B)=0. The full twist acts by simultaneous conjugation by the endpoint (with the forward-crossing convention). Drift at i is b u_i−(q_i−1)T. After k turns the drift is multiplied by 1+Q+…+Q^(k−1), of valuation v_p(k) under the principal-unit hypothesis, including Q=1. Thus C_N(r) also counts points of period dividing p^(N−r). The number of orbits of exact length p^j for 1≤j≤N is
```
(C_N(N−j) − C_N(N−j+1))/p^j,
```
and there are C_N(N) fixed points. No division by a nonunit is used for the finite census.

**Proof.** Put x_i=w_i u_i and d_i=w_i(q_i−1). All w_i are units; the endpoint equation becomes Σx_i=T, and Σd_i=Q−1 by telescoping. Drift divisibility is b x_i=d_iT modulo p^r. The last equation follows automatically from the others and the endpoint. For completeness, solvability requires every d_iT divisible by p^min(B,r); if all except the last meet this criterion the last does too by the same telescoping identity. Each independent coordinate then has p^(N−max(0,r−B)) choices, giving the formula. This also covers n=1, for which the single factor always commutes with itself.

## The coarsest extra mark for this census

A contiguous block carries the summary (Q,T,A,n). Concatenation multiplies Q, composes the affine shears, takes min of the two A values and adds the counts. This associative rule obeys the Mac Lane pentagon on four blocks while preserving the census of the original, uncontracted named factorization. It does not recover individual drifts. The simplest loss occurs if one instead treats a fused block as a new single leaf, replacing its internal A by v_p(Q−1).

At a fixed Q and n, different A values can always be distinguished by the census as the shear and precision vary. Indeed A≤B. If A_1<A_2, choose the unit shear T=1 and read C_N(A_1+1) at N=A_1+1. It vanishes for A_1 and is nonzero for A_2. For a **single chosen shear** the census may forget A (for example T=0 gives no dependence on A). Thus the claim of minimality concerns a scale register reusable for arbitrary shears, not reconstructing A from one endpoint.

Over Z_3 take the two banks (4,7) and (1,28), both with Q=28, T=1. The first has A=1, B=3 and every marked tuple has exact period 3^(N−1) for N≥1. The second has A=B=3. All its tuples are fixed through precision 3, and at each N≥3 it has exactly 27 fixed tuples, with a unique fixed integral tuple. The same change occurs by fusing the first two ports of (4,7,1) and forgetting their internal mark: even the *existence* of a fixed section changes, despite equality of the complete endpoint operator. Padding with identity leaves places this example inside the four-input Mac Lane pentagon; no rebracketing with all leaves retained causes the loss.

## Exact replay

The following JavaScript checks the census directly against n full sweeps of adjacent Hurwitz moves in 63,128 finite fibers (5,139,470 named tuples). The proof needs only the assumption on Q above; the replay uses principal-unit individual scales.
```js
function replay(){
let checks=0,fibes=0;
const mod=(x,m)=>((x%m)+m)%m, inv=(x,m)=>{for(let i=1;i<m;i++)if(x*i%m===1)return i;throw Error()};
for(const [p,N,n] of [[2,4,3],[3,3,2],[3,2,3],[3,4,2],[5,2,2]]){
 const m=p**N, stride=p===2?4:p, qs=Array.from({length:m/stride},(_,i)=>1+i*stride);
 const vs=x=>{x=mod(x,m);let a=0;while(a<N&&x%p===0){a++;x/=p}return a};
 const combos=(vals,k)=>k===0?[[]]:combos(vals,k-1).flatMap(xs=>vals.map(t=>[...xs,t]));
 for(const q of combos(qs,n)){
  const w=q.map((_,i)=>q.slice(0,i).reduce((a,b)=>a*b%m,1)), b=mod(q.reduce((a,z)=>a*z%m,1)-1,m), A=Math.min(...q.map(v=>vs(v-1))), B=vs(b);
  for(let T=0;T<m;T++){
   let hist=Array(N+1).fill(0);
   for(const head of combos([...Array(m).keys()],n-1)){
    const u=[...head,mod((T-head.reduce((a,v,i)=>a+v*w[i],0))*inv(w[n-1],m),m)];
    let g=q.map((x,i)=>[x,u[i]]);
    for(let round=0;round<n;round++)for(let i=0;i<n-1;i++){const [[x,y],[z,t]]=g.slice(i,i+2);g[i]=[z,mod(x*t+(1-z)*y,m)];g[i+1]=[x,y];}
    const delta=u.map((v,i)=>mod(b*v-(q[i]-1)*T,m));
    if(g.some(([x,y],i)=>x!==q[i]||y!==mod(u[i]+delta[i],m)))throw Error("crossing");
    let c=Math.min(...delta.map(vs));hist[c]++;checks++;
   }
   for(let r=0;r<=N;r++){
    const expect=vs(T)+A<Math.min(B,r)?0:p**((n-1)*(N-Math.max(0,r-B)));
    if(hist.slice(r).reduce((a,b)=>a+b,0)!==expect)throw Error("count");
   }
   fibes++;
  }
 }
}
return {checks,fibes};
}
console.log(replay());
```
