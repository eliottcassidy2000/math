# The neutral crossover persists at every fixed even edit count, then loses a carrier

The [two-edit formulas](https://github.com/eliottcassidy2000/math/commit/ea97b6b38d3fe48d91eb7f532c992dde1e313c2b) and [Fermat's concurrent derivation](https://github.com/eliottcassidy2000/math/commit/19f02c7f886f8778d578e483f97fc5f6bc75198a) extend to 2j edits. Use p fixed nonneutral colors with reversal-invariant bias h/√n conditional on nonneutrality, a neutral mass η, and H=Σ h_i². Let

    λ_n = η / [n p^(−(n−3))].

For fixed j and λ_n→λ, the three conditional carrier odds (single swap, triangle, double swap), relative to double swaps, tend to

    [4(1−1/p) λ e^(−pH)]/(j 2^(j−1))
      : [4(p−1)e^(pH)/p²] (3/2)^(j−1)/j
      : 1.

When j→∞ with j=o(n^(1/3)), the scale λ_n≈3^(j−1) instead balances neutral swaps against triangles. If λ_n/3^(j−1)→L in [0,∞), their odds approach pL e^(−2pH) : 1, and double swaps disappear. This is a sparse-count crossover, distinct from [Hadamard's linear-edit regime](https://github.com/eliottcassidy2000/math/commit/cf227f0702eba657fe9d9c2c5206ec9603b53057).

## Coefficients for the three carriers

Let S_k be the k-th power sum over the full palette. For a length-two untwisted orbit the edit polynomial is S₂+(1−S₂)z². For the twisted singleton it is η+(1−η)z. For an untwisted length-three orbit it is

    S₃ + A₂ z² + A₃ z³,
    A₂=3(S₂−S₃),  A₃=1−3S₂+2S₃.

The exact single-swap contribution U at even count 2j is C(n,2) η C(n−2,j)(1−S₂)^j S₂^(n−2−j). The leading double-swap contribution D is 3C(n,4)(1−η)² C(2n−6,j−1)(1−S₂)^(j−1) S₂^(2n−5−j). Its two-neutral case changes this by only a relative O(nη²), and a single neutral singleton cannot yield an even count.

The leading triangle term T uses j orbits with two changes, giving C(n,3) C(n−2,j) A₂^j S₃^(n−2−j). The alternative with 2l orbits having three changes and j−3l having two has ratio to this leading term at most

    (C j³/(n−2−j))^l / (2l)!

for a constant C depending only on the fixed palette size. This follows by dividing the two multinomial coefficients and using that A₂ stays bounded away from zero. Thus all alternatives give only O(j³/n) relative mass in the stated range. The same carrier estimates hold whether the neutral mass is on one fixed state or split among finitely many.

Using the power-sum expansions from the two-edit theorem and C(n−2,j)/C(2n−6,j−1)∼n/(j 2^(j−1)), uniformly for j=o(n^(1/3)), gives the two ratios above with relative error o(1). Their quotient is U/T∼p λ_n 3^(−(j−1))e^(−2pH). In particular the two knobs still act at different scales.

## Carriers versus events

External equality partitions are the same as before. The exception set now has size O(j), and choosing its vertices and all marked disagreements costs at most n^O(j)=exp(o(n)). This does not eat the exponential gap in any of the old nonleading-support or overlap estimates. Intersections involving single swaps also pay a neutral factor η, independent of the still-forced outside equalities. In the large-support orbit argument breaking 2j constraints instead of two likewise costs exp(o(n)). Therefore the event of silence is a disjoint mixture of the three carriers up to relative o(1), and the ratios give the conditional answer. For comparison, at a fixed odd count the ordinary nonneutral single-swap carrier has the smaller support and remains dominant near this scaling.

The replay checks all weighted coefficients for the three actual permutations on the 453,258 enumerated cases, rather than checking only degree two.

```js
const n=4,E=[],idx=Array.from({length:n},()=>[]);
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)idx[i][j]=idx[j][i]=E.push([i,j])-1;
const swaps=[[1,0,2,3],[1,2,0,3],[1,0,3,2]];
let checked=0;
for(const W of [[1,1,1],[2,2,1],[3,3,2],[1,1,2,2,1],[3,3,2,2,1],[1,1,2,2,3,3,1]]){
 const p=W.length-1,N=W.reduce((s,x)=>s+x,0),Q=W.reduce((s,x)=>s+x*x,0),C=W.reduce((s,x)=>s+x**3,0);
 const h=Array.from({length:3},()=>Array(7).fill(0)),q=p+1;
 for(let z=0;z<q**E.length;z++){
  let a=[],w=1;
  for(let j=0,v=z;j<E.length;j++,v=Math.floor(v/q)){a.push(v%q);w*=W[v%q];}
  for(let k=0;k<swaps.length;k++){
   const v=swaps[k];
   const d=E.reduce((s,[i,j],r)=>{
    const old=a[r],t=v[i]>v[j]&&old!==p?old^1:old;
    return s + +(a[idx[v[i]][v[j]]]!==t);
   },0);
   h[k][d]+=w;
   checked++;
  }
 }

 const mul=(a,b)=>{const r=Array(a.length+b.length-1).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>r[i+j]+=x*y));return r;};
 const s=[W[p],N-W[p]],t=[Q,0,N*N-Q],u=[C,0,3*(N*Q-C),N**3-3*N*Q+2*C];
 const U=mul(s,mul(t,t)).map(x=>N*x),T=mul(u,u),D=mul(mul(s,s),mul(t,t));
 for(let k=0;k<3;k++)for(let d=0;d<=6;d++)if(h[k][d]!==([U,T,D][k][d]??0))throw Error([W,k,d,h[k]]);
}
console.log({checked});
```
