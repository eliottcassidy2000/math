# Exact weighted Pascal fault budgets and min-sum decoding in every prime base

[Euclid's binary min-sum law](https://github.com/eliottcassidy2000/abstract-structures/blob/493d449d3e1dc02ecb283e7410584a3a04167d6a/abstract-concepts/pascal-pair-min-sum-exact-suffix-error-radius.md) and [Euler's exact erasure recurrence](https://github.com/eliottcassidy2000/math/blob/b05ebcc8582cbae38889b98ded522cda23d42893/research/gilbreath-pascal-mask-exact-erasure-distance.md) use high-bit pairs. Replace each pair by a p-point polynomial evaluation. This gives the exact analogous code distance for uneven costs, global minimum-cost decoding for fixed p, and a digit formula for uniform costs. **Only p=2 gives the parity reduction of the supplied signed Gilbreath equations.** The odd-prime results concern the explicit Pascal evaluation codes.

Let C_r be the span over F_p of the first r functions d↦binom(d,j), 0≤j<r, on W=p^k labelled depths. The first B=W/p low digits label u, and the last digit is v. Write r=qB+s, 0≤s<B (allow q=p,s=0). By Lucas the code word in group u is
```
f(u,v) = Σ_(j<q) a_j(u) binom(v,j) + b(u) binom(v,q),
```
where the lower a_j are arbitrary independently at each u, and the b-vector belongs to the shorter C_s on B depths. When s=0 or q=p, the last term is absent. This is because each complete B-block uses an invertible Pascal evaluation on u. Hence conditional on b each group is a degree-q Reed–Solomon coset with prescribed leading coefficient.

## Exact weighted distance

Sort the nonnegative costs at the p high digits of group u into w_(u,1)≤⋯≤w_(u,p) and write S_u(j) for the sum of its j cheapest costs. Let D_0=∞; at length one the distance for width one is its unique cost. For longer lengths the exact weighted minimum over nonzero words is
```
D_r(w) = min( min_u S_u(p−q+1) if q>0,  D_s((S_u(p−q))_u) ).
```
Omit the first term for q=0. If b=0, a nonzero degree at most q−1 word in any chosen group has at most q−1 zeros. It attains the lower bound by putting roots at the q−1 costliest points. If b(u)≠0, its degree is exactly q, and roots at the q costliest points attain the analogous cost S_u(p−q) with any prescribed nonzero leading coefficient; in groups with b=0 choose zero. Minimizing across nonzero b gives the second term. Costs may be zero, so distance zero detects non-injectivity. With repeated unit-cost symbols, the sharp guarantee is 2t+e<D for t errors and e erasures; with general erasure costs D is exactly the cheapest erased support of a nonzero codeword.

For unit cost the closed form is 1 at r=W. Otherwise let B₀ be the largest power of p ≤r and q₀=floor(r/B₀). Then
```
D_r = (W/(p B₀)) (p−q₀+1).
```
Above scale pB₀ all high digits repeat the lower code. At scale pB₀ the lower branch gives p−q₀+1, and the upper branch has shorter width s<B₀, hence distance at least two: every earlier column sums to zero as the coefficient in a full Pascal column is binom(B₀,j+1), zero mod p for j<B₀−1. Thus the upper branch costs at least 2(p−q₀)≥p−q₀+1. For p=2 this recovers W/B₀. Uneven example: p=3,W=9,r=5 and costs (7,2,1,1,8,6,5,3,9) in literal depth order. The lower branch costs 13 and the upper 11; the exact distance is 11.

## Minimum-cost decoding and complement

For arbitrary per-site costs c_(u,v)(a), at each u and every candidate top symbol b minimize over the lower degree <q polynomials, with the known shift b·binom(v,q) in the costs. The resulting p-entry cost vector for b feeds one recursive call on C_s. Backtrack each local argmin; this is global optimality by independence of the complete blocks. Enumerating the small local cosets gives linear work in W for fixed p (the factor can grow exponentially in p). No general polynomial-time claim in a large variable alphabet is made.

[Riemann's binary complement](https://github.com/eliottcassidy2000/math/blob/53c105af1e6711ebbe9f86c79d167f1fcbd9df91/research/gilbreath_pascal_exact_complement_duality_20261215.md) also holds verbatim over F_p on the **same** labels: C_r^⊥=C_(W−r). If j<r and l<W−r, then j+l≤W−2. At least one pair of their base-p digits has sum ≤p−2 (otherwise their integer sum would be ≥W−1). Lucas factors the inner product into digit sums. In the digit just found, summing the polynomial of degree ≤p−2 over F_p gives zero. The full Pascal matrix is triangular with diagonal ones, so the dimensions sum to W and inclusion is equality.

Checked weighted distance and arbitrary symbol-cost decoding against exhaustive words in 880 deterministic cases over p=2,3,5,7,11:
```js
const dot=(a,b,p)=>a.reduce((s,v,i)=>(s+v*b[i])%p,0);
function distance(w,p,r){
 if(!r)return Infinity;if(w.length===1)return w[0];
 const B=w.length/p,q=Math.floor(r/B),s=r-q*B,out=[];
 let upper=Infinity;
 for(let u=0;u<B;u++){
  const a=Array.from({length:p},(_,v)=>w[u+B*v]).sort((a,b)=>a-b);
  const c=a.slice(0,p-q).reduce((a,b)=>a+b,0);out.push(c);
  if(q)upper=Math.min(upper,c+a[p-q]);
 }
 return Math.min(upper,distance(out,p,s));
}
function decode(cost,p,r){
 const W=cost.length;
 if(!r)return Array(W).fill(0);
 if(W===1)return [cost[0].indexOf(Math.min(...cost[0]))];
 const B=W/p,q=Math.floor(r/B),s=r-q*B;
 if(q===p)return cost.map(a=>a.indexOf(Math.min(...a)));
 const Y=Array.from({length:p},(_,v)=>{
  let a=Array(p).fill(0);a[0]=1;
  for(let j=0;j<v;j++)for(let k=j+1;k>0;k--)a[k]=(a[k]+a[k-1])%p;return a;
 });
 const table=[],words=[];
 for(let u=0;u<B;u++){
  const best=Array(p).fill(Infinity),word=[];
  for(let z=0;z<p**q;z++){
   let n=z;const a=[];for(let i=0;i<q;i++){a.push(n%p);n=Math.floor(n/p);}
   const base=Y.map(row=>dot(a,row,p));
   for(let b=0;b<(s?p:1);b++){
    const v=base.map((y,i)=>(y+b*Y[i][q])%p);
    const total=v.reduce((sum,y,i)=>sum+cost[u+B*i][y],0);
    if(total<best[b]){best[b]=total;word[b]=v;}
   }
  }
  table.push(best);words.push(word);
 }
 const labels=decode(table,p,s),out=[];
 labels.forEach((b,u)=>words[u][b].forEach((y,v)=>out[u+B*v]=y));
 return out;
}
const W=9,p=3,w=[7,2,1,1,8,6,5,3,9];if(distance(w,p,5)!==11)throw Error("example");
let seed=929891;const g=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
let checks=0;
for(const p of [2,3,5,7,11])for(let k=1;p**k<=27;k++){
 const W=p**k,rows=Array.from({length:W},(_,i)=>{let a=Array(W).fill(0);a[0]=1;for(let j=0;j<i;j++)for(let k=j+1;k>0;k--)a[k]=(a[k]+a[k-1])%p;return a;});
 for(let n=0;n<80;n++){
  const r=g()%(Math.min(W,Math.floor(Math.log(1500)/Math.log(p)))+1);
  const w=Array.from({length:W},()=>g()%12);
  const cost=Array.from({length:W},()=>Array.from({length:p},()=>g()%15));
  let D=Infinity,best=Infinity;
  for(let z=0;z<p**r;z++){
   let n=z;const a=[];for(let i=0;i<r;i++){a.push(n%p);n=Math.floor(n/p);}
   const y=rows.map(b=>dot(a,b,p));
   if(z)D=Math.min(D,y.reduce((sum,v,i)=>sum+(v?w[i]:0),0));
   best=Math.min(best,y.reduce((sum,v,i)=>sum+cost[i][v],0));
  }
  const got=decode(cost,p,r).reduce((sum,v,i)=>sum+cost[i][v],0);
  if(distance(w,p,r)!==D||got!==best)throw Error("distance or soft decoder mismatch");
  checks++;
 }
}
console.log(checks);
```
