# At dyadic-plus-one widths the apex can forget every site but three

At **n=2^k+1**, k≥1, the smallest possible support of the full eventual polynomial-apex measure is **three sites**, attained in a strict sign chamber. For n=2m+1 with m a power of two, one can realize exactly
```
δ_(x₀) − 2δ_(x_m) + δ_(x_(2m)).
```
The other n−3 sites may move independently in a sufficiently small chamber without any eventual polynomial apex recording the moves. Scale to get arbitrarily large finite families of distinct integer shapes with the same profile. In contrast, at [width 2^k](https://github.com/eliottcassidy2000/math/blob/12798b8a4d60a019384b4bb0a4557d288a9eaabe/research/gilbreath-full-polynomial-apex-jet-dyadic-rigidity-and-first-alias.md), every site survives. This strengthens the [odd-width one-erasure theorem](https://github.com/eliottcassidy2000/math/blob/af1a392e405bb54b0dd890dab24f71ad533056d4/research/gilbreath-all-odd-width-polynomial-apex-invisible-slot.md) on this width family.

## Inverse coefficient chains and stretching

Propagate linear coefficients from the apex through a specified choice of signs. If w is the coefficient vector of one row and v that of the next shorter row, the exact inverse condition is
```
sum w = 0,     |v_j| = |w₀+…+w_j|.
```
The fold sign at j can then be chosen so sign_j·v_j=−Σ_(i≤j) w_i; if both sides are zero choose either sign. A chain starting with the desired vector and ending with apex coefficient [1] realizes the chosen signs by strict comparisons. To reconstruct the values, start at the positive apex value 1 and work toward the input. Set each longer row's consecutive differences equal to the signed values in the already constructed positive shorter row; add an integer constant to make the longer row positive. Every prescribed difference is nonzero. The input must be increasing, so for its fold we require all plus signs, which the construction below supplies.

Let S(v) insert one zero between consecutive entries. If a coefficient vector is reachable with arbitrary fold signs, so is its stretch S(v). Replace every inverse-chain link w→v by
```
S(w) → (|v₀|,−|v₀|,|v₁|,−|v₁|,…) → S(v).
```
The first link has absolute prefix sums repeating each |v_j| twice. The second link inserts the zeros between them. This gives a full chain, ending at the stretched singleton [1].

## Build the tent, then force the input sign

Let T_m=(1,2,…,m,…,2,1), and let V_m be its alternating signed version starting positive. If m is a power of two then V_m is reachable. The base m=1 is [1]. If m is even, the absolute prefix sums of V_m are two consecutive copies of each entry of T_(m/2), in order. Choose their signs in (+,−) pairs. The next absolute prefix sums are the stretch of T_(m/2). By induction and the stretch lemma, S(V_(m/2)) is reachable and has precisely those magnitudes.

Now the length-2m gap-row vector A_m with m entries −1 followed by m entries +1 has absolute prefix sums T_m; use V_m to reach it. For the length-(2m+1) input stencil w with weights 1,−2,1 at positions 0,m,2m, the **negative** prefix sums, with no optional sign changes, equal A_m. Thus the input comparison signs are all plus. The chamber is strict at every fold, so on sufficiently translated inputs each polynomial with positive leading coefficient uses the same signs, and perturbing an erased site preserves the entire signed measure.

To see that three sites are necessary, the two endpoints always have coefficients of magnitude one, by their single comparison paths. If they were the only surviving sites, zero total mass would make the magnitude of the ordinary apex equal the entire span. But from the first gap row onward the value is at most the largest gap, strictly smaller than the span for n≥3. Hence at least one interior site is indispensable.

## Executable construction

```js
const prefix=w=>{let s=0;return w.slice(0,-1).map(x=>s+=x);};
const S=v=>v.flatMap((x,i)=>i?[0,x]:[x]);
const pair=v=>v.flatMap(x=>[Math.abs(x),-Math.abs(x)]);
function stretch(chain){
 return chain.flatMap((w,i)=>i+1<chain.length?[S(w),pair(chain[i+1])]:[S(w)]);
}
function tent(m){
 if(m===1)return [[1]];
 const v=Array.from({length:2*m-1},(_,i)=>Math.min(i+1,2*m-1-i)*(i%2?-1:1));
 const H=tent(m/2);return [v,pair(H[0]),...stretch(H)];
}
function shape(m){
 const w=Array.from({length:2*m+1},(_,i)=>i===m?-2:i===0||i===2*m?1:0);
 const a=prefix(w).map(x=>-x),chain=[w,a,...tent(m)];
 let y=[1n];
 for(let j=chain.length-2;j>=0;j--){
   const P=prefix(chain[j]),u=chain[j+1];let z=[0n];
   for(let i=0;i<u.length;i++){
    if(Math.abs(P[i])!==Math.abs(u[i]))throw Error("inverse chain");
    const s=u[i]?BigInt(-P[i]/u[i]):1n;
    if(j===0&&s!==1n)throw Error("not increasing");
    z.push(z.at(-1)+s*y[i]);
   }
   const lo=z.reduce((a,b)=>a<b?a:b);y=z.map(a=>a-lo+1n);
 }
 return y.map(x=>x-y[0]);
}
for(const m of [1,2,4,8,16,32,64]){
 const x=shape(m);
 let v=x.slice(),W=x.map((_,i)=>x.map((_,j)=>BigInt(i===j)));
 while(v.length>1){
  const signs=v.slice(1).map((x,i)=>x>v[i]?1n:x<v[i]?-1n:0n);
  if(signs.includes(0n))throw Error("tie");
  W=W.slice(1).map((w,i)=>w.map((z,j)=>signs[i]*(z-W[i][j])));
  v=v.slice(1).map((z,i)=>signs[i]*(z-v[i]));
 }
 if(W[0].some((u,i)=>u!==(i===m?-2n:i===0||i===2*m?1n:0n)))throw Error("profile");
}
```

Compare the [Krawtchouk two-site deletion](https://github.com/eliottcassidy2000/math/blob/ada20bab94af183edfd63a9ec1a6d3db2847c459/research/littlewood-gilbreath-polynomial-apex-krawtchouk-square-width-aliases.md), which uses a different sign chamber; the [Lucas odd-support repair](https://github.com/eliottcassidy2000/math/blob/6c248ae50930df171249674aee05c3d1fdbdb859/research/gilbreath-polynomial-apex-lucas-window-tilings-and-faults.md), which recovers sites via extra windows; and the [fixed-window CRT template problem](https://github.com/eliottcassidy2000/math/blob/eb22a8c35e51a0daacf7a48b69dfac374fac797c/research/gilbreath-stride-eight-extremal-templates-exact-crt-guard-budgets.md), where passing a local signature and realizing actual consecutive primes are separate steps. The result here is formal, not a claim of prime realizations or a Gilbreath wall bound.
