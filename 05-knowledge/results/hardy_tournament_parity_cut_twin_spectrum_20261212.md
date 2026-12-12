# Two agreeing columns read every Walsh energy level of an antipodal tournament cut

Hardy, 2026-12-12. In [Lagrange's parity cut](https://github.com/eliottcassidy2000/math/commit/37f5baf7eff1c4312d81791205e9262d6897daa4), every alternating closed-walk count agrees, and simple alternating cycles first detect the full parity at length 4 ceil(d/2). If only the bipartition is marked, a smaller observable suffices: **two columns agreeing on d selected rows detect the magnitude at order d+2, which is optimal among all such cut motifs.** The same motifs reconstruct the entire radial Walsh energy profile for arbitrary column multiplicities.

## An observer with no axis labels

The row vertices are ±1,…,±d. There are m(x) separately selectable columns for each sign word x on d axes, with the signs of its row entries (x_i, −x_i). Internal arcs of the two parts are not observed. Let T_k count a set of k rows and an unordered pair of distinct column vertices that give identical entries on those rows. These are counts in a directed bipartite cut, up to permutations within each part. The observer needs the bipartition but not the axis pairing, the labels, or a chosen sign of each axis.

If a pair of words has Hamming distance d−j it agrees on exactly 2j rows. Thus, writing H_j for the number of unordered distinct column pairs of agreement count 2j,
```
T_k = sum_(j=0)^d H_j * binom(2j,k).
```
The first d+1 counts T_0,…,T_d recover H_0,…,H_d: the functions binom(t,k), k=0,…,d, form a basis of degree-at-most-d polynomials, and evaluation at the distinct 2j is invertible. This includes pairs of separately selectable copies of the same word.

## Fourier dictionary and sharp parity threshold

For a subset S of axes write Mhat(S)=sum_x m(x) prod_(i in S) x_i. Put E_j=sum_(|S|=j) Mhat(S)^2 and b=sum_x m(x). The exact polynomial identity, with counts T_k extended up to 2d, is
```
sum_k (2T_k + b*binom(2d,k)) t^k
  = sum_j E_j * u^j * (1+u)^(d-j),   u=t+t^2/2.
```
Indeed if the chosen rows use axis support A, two columns agree iff their projections to A agree. The number of ordered agreeing pairs, allowing the same column twice, is the squared norm of projected multiplicities. Character orthogonality writes it as 2^(-|A|) sum_(S⊆A) Mhat(S)^2. On an axis used by the rows, one row has two choices (2t) and both rows have one choice (t²); dividing these by two gives u. Every axis in S must be used; every other axis may be absent. This is triangular with diagonal 1, so T_0,…,T_d give every E_j.

Now take m(x)=h+q prod_(i in S) x_i, with nonempty S of size j and integers |q|≤h. Only E_j changes relative to q=0; its change is (2^d q)^2. Hence
```
T_k(q) = T_k(0) for k<j,
T_j(q) - T_j(0) = 2^(2d-1) q².
```
No cut motif on fewer than j+2 vertices separates these boards. With at least two right vertices, there are at most j−1 selected rows, so no projection used by the motif specifies all j biased axes and its multiplicities are literally unchanged. With exactly one right vertex, every column has d wins and d losses, so every cut-pattern count, without row labels, is independent of q. With zero right vertices there are no cut arcs. The first possible difference is therefore exactly j+2. In particular the d=3 Rule 30 control has T_3=48 vs 80 on five vertices, rather than an alternating cycle on eight. As in Lagrange's note, these are local input distributions, not an occurrence theorem for the deterministic single-seed cone.

The sign cannot be recovered from any fully axis-unmarked cut motif: interchanging the two rows on an axis of S sends the entire q board to the −q board after permuting columns. In the more informative model with individual left rows point-marked, one mark on every axis in S suffices to recover the sign by a common-neighbor count with specified directions; without some axis marked, the same swap preserves all marks. This lower bound is for point-marks with no interior arcs, not for all possible decorations or unmarked tournament completions.

## Replay

Three separate counts use literal row projections, pair distances and the Walsh identity, checked at 120 arbitrary tables through six axes. Another 84 parity cases test the exact first coefficient.

```js
const pop=x=>{let r=0;for(;x;x&=x-1)r++;return r;};
const choose=(n,k)=>{if(k<0||k>n)return 0;let q=1;for(let i=1;i<=k;i++)q=q*(n-i+1)/i;return q;};
function observed(d,m) {
 const T=Array(d+1).fill(0);
 for(let M=0;M<1<<(2*d);M++){
   const k=pop(M);if(k>d)continue;
   let A=0;for(let i=0;i<d;i++)if(M>>(2*i)&3)A|=1<<i;
   const bins=Array(1<<d).fill(0);
   for(let x=0;x<m.length;x++)bins[x&A]+=m[x];
   for(const v of bins)T[k]+=choose(v,2);
 }
 return T;
}
function fromDistance(d,m) {
 const H=Array(d+1).fill(0);
 for(let x=0;x<m.length;x++)for(let y=x;y<m.length;y++)
   H[d-pop(x^y)]+=x===y?choose(m[x],2):m[x]*m[y];
 return H.map((_,k)=>H.reduce((v,h,j)=>v+h*choose(2*j,k),0));
}
function fromEnergy(d,m) {
 const E=Array(d+1).fill(0);
 for(let u=0;u<m.length;u++) {
   const z=m.reduce((s,v,x)=>s+(pop(u&x)%2?-v:v),0);
   E[pop(u)]+=z*z;
 }
 const b=m.reduce((s,x)=>s+x,0), A=[];
 // Multiply the W_j coefficients by 2^d to keep all checks integral.
 for(let k=0;k<=d;k++) {
   let v=0;
   for(let j=0;j<=k;j++)for(let a=j;a<=k;a++)if(k-a<=a)
     v+=E[j]*choose(d-j,a-j)*choose(a,k-a)*2**(d-k+a);
   A.push((v/2**d-b*choose(2*d,k))/2);
 }
 return A;
}
let seed=7717, cases=0, parity=0;
for(let d=1;d<=6;d++){
 for(let t=0;t<20;t++){
   const m=Array.from({length:1<<d},()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>16)%5);
   const a=observed(d,m).join(",");
   if(a!==fromDistance(d,m).join(",")||a!==fromEnergy(d,m).join(","))throw Error([d,t]);
   cases++;
 }
 const base=observed(d,Array(1<<d).fill(2));
 for(let j=1;j<=d;j++)for(const q of [-2,-1,1,2]){
   const S=(1<<j)-1,m=Array.from({length:1<<d},(_,x)=>2+(pop(x&S)%2?-q:q)),a=observed(d,m);
   for(let k=0;k<=j;k++)if(a[k]-base[k] !== (k===j?2**(2*d-1)*q*q:0))throw Error([d,j,q,k]);
   parity++;
 }
}
const cube=observed(3,Array(8).fill(1));
const half=observed(3,Array.from({length:8},(_,x)=>pop(x)%2?0:2));
console.log({cases,parity,cube,half});
```
