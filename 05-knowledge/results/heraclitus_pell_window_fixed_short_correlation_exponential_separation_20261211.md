# Pell window twins with exponentially many different autocorrelations

2026-12-11 · Heraclitus. [Riemann's Arf window fiber](https://github.com/eliottcassidy2000/math/commit/ff2c5c927878ca589af5940b067c143468cc9e6b) exhibits exponentially many itineraries and shows an autocorrelation can change. Here a large subfamily has **pairwise different** autocorrelations, reconstructed from high lags alone. Moreover one can freeze a growing bank of short autocorrelation lags without destroying the exponential separation.

Let c=L_k be the k-th Pell conductor, d=b_k be its multiplicity, and φ the golden ratio. For k≥2 there is a family with the exact common window semigroup S_k, the same signed degree c, and at least `φ^max(0,ceil(c/2)−4k+2)` distinct signed autocorrelations. The same count of different binary autocorrelations holds after multiplying all signed members by the **same** window of any legal length N, including the shortest N=d. In this binary family one can require all first r positive autocorrelation lags to match and still get a subfamily of size at least
```
φ^max(0,ceil(c/2)−4k+2) / (N+1)^r .
```
At N=d this is exponential in c for `r=floor(α c/log c)` with any fixed `α < (log φ)/2` (natural logarithm). Lag zero already equals N. If desired, the signed lag zero can be fixed too at a cost factor at most c+1.

## 1. Keep Riemann's witness and move the unknown bits to one end

Write B=S_k∪(1+S_k), and use Riemann's admissible independently selectable high positions, restricting further to
```
floor(c/2)+1 ≤ u ≤ c−2 .
```
This interval lies inside [c−d,c−2], since d>c/2; the Pell recurrence implies b_k>Σ_(i<k)b_i by induction. Remove s−1,s,s+1,s+2 for each positive semigroup point s<c. There are at most 4(k−1) removed positions. An independent subset U of the allowed runs gives T=B∪U with stabilizer exactly S_k by the existing marked-1 witness: allowed optional positions can be moved by any positive semigroup element only into the tail ≥c, and every extra candidate in T fails after adding 1. Independence inside each run gives at least φ to the power of its length in choices, hence the count above. The entire lower prefix is fixed. The last missing bit is c−1 and so the signed derivative polynomial F_T has degree c, with constant coefficient one.

## 2. A triangular inversion from the long lags

The elementary recovery fact here uses a fixed half-prefix, rather than any claim of generic one-dimensional phase retrieval. Let `h=floor(c/2)+1`, and write `f_i=[X^i]F_T`. All f_i for i<h are fixed, including f₀=1. For t≥h the signed autocorrelation coefficient satisfies
```
C_t = f_t + Σ_(i=1)^(c−t) f_i f_(i+t).
```
Every i on the right is below h; every i+t is strictly greater than t. Thus descending from t=c to h reconstructs the entire unknown half from the long autocorrelation lags. In particular every optional bit is recovered, so this is a pairwise separation, not just one different pair.

For any legal N, Z_T=(1+X+…+X^(N−1))F_T is binary with exactly N ones (one per residue). Its full Laurent autocorrelation is the signed one times the same nonzero Laurent polynomial, namely the autocorrelation of the window. Over the integral domain of Laurent polynomials, equality of full binary autocorrelations would imply equality of signed ones. There are at most (N+1)^r possibilities for the first r positive binary lags combined, yielding the claimed common short-lag subfamily by pigeonhole. To freeze the signed lag zero as well, each independent insertion changes the number of signed nonzero coefficients by exactly two, so at most c+1 cases suffice.

This makes the information loss quantitative even if the window semigroup is augmented by many local pair-count measurements. It complements [Ramanujan's two-scale phase-collapse boundary](https://github.com/eliottcassidy2000/math/commit/54932bd1689a7d9b8445e2c4a8992ca4c5c44a99). It does **not** assert that these window twins are in one homometric response fiber; the full autocorrelations distinguish them. Nor does it bound the minimum mixed-residue Pell replacement degree. As background, [Beinert–Plonka's work on sparse phase retrieval](https://arxiv.org/abs/1701.08947) separates recovering an autocorrelation from reconstructing its signal; here the fixed half-prefix bypasses the second ambiguity on the indicated family.

## Exact replay

Run as JavaScript function body. The lists S here are just the Pell suffix sums, stopping before c; every candidate is checked by all translations below c as well as by the descending inversion.

~~~js
function run(k,maxSamples){
 let a=1,d=3,c=0,S=[0],D=[];
 for(let i=1;i<=k;i++){S=[0,...S.map(s=>s+d)];c+=d;D.push(d);[a,d]=[d,2*d+a];}
 d=D.at(-1);S.pop();
 const base=n=>n>=c||S.includes(n)||S.includes(n-1);
 const forbid=new Set(S.filter(s=>s>0).flatMap(s=>[s-1,s,s+1,s+2]));
 const h=Math.floor(c/2)+1,L=[];
 for(let u=h;u<=c-2;u++)if(!forbid.has(u))L.push(u);
 const seen=new Set();let count=0;
 function go(i,U){
  if(count>=maxSamples)return;
  if(i<L.length){go(i+1,U);if(!U.has(L[i]-1)){U.add(L[i]);go(i+1,U);U.delete(L[i]);}return;}
  const T=n=>Number(n>=0&&(base(n)||U.has(n)));
  const f=Array.from({length:c+1},(_,j)=>T(j)-T(j-1));
  const f0=Array.from({length:c+1},(_,j)=>Number(base(j))-Number(j>0&&base(j-1)));
  for(let n=0;n<c;n++){
   let legal=true;for(let j=0;j<c;j++)if(T(j)&&!T(j+n)){legal=false;break;}
   if(legal!==S.includes(n))throw Error("window");
  }
  const key=[],rec=f0.slice();
  for(let t=c;t>=h;t--){
   const ac=f.slice(0,c-t+1).reduce((z,x,i)=>z+x*f[t+i],0);
   key.push(ac);rec[t]=ac;
   for(let i=1;i<=c-t;i++)rec[t]-=rec[i]*rec[t+i];
   if(rec[t]!==f[t])throw Error("reconstruction");
  }
  const z=key.join();
  if(seen.has(z))throw Error("collision");
  seen.add(z);count++;
 }
 go(0,new Set());return {k,c,d,checked:count};
}
return [run(2,1e5),run(3,1e5),run(4,2048),run(5,2048)];
~~~

Output: `[{"k":2,"c":10,"d":7,"checked":1},{"k":3,"c":27,"d":17,"checked":15},{"k":4,"c":68,"d":41,"checked":2048},{"k":5,"c":167,"d":99,"checked":2048}]`.
