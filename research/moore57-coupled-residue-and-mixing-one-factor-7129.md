# A complementary Moore-57 factor crosses every bisection at least 7,129 times

**Conditional on existence of Moore-57**, one of any two covering 29-factors simultaneously has expansion at least **7,129/1,625** and at least **5,229** crossings on every cut with smaller shore at least 301. This combines the [four-cell residue](https://github.com/eliottcassidy2000/math/blob/ad778aa2fe916febb4c31f184886f1bbb6ae4928/research/fermat-moore57-signed-residue-expansion-548-over-125.md) and the [simultaneous-profile strategy](https://github.com/eliottcassidy2000/math/blob/3a63e7721aaf91ff1e754fd88f809908b94e686b/research/moore57-complementary-factors-uniform-expansion.md). The new constraints are a second signed residual inequality when both cuts are nearly balanced, and a retained mixing defect when only one is.

## A second local residual inequality

Use the notation N=3250, x,y cut spins; z=xy, X,Y,Z their sums, U=X²+Y², and a=(7I−A)x, b=(7I−A)y, r=(A+8I)z. For the common cut count B, define M by 8B=35N−50U/N+M. As in the linked proof,
```
15M = ||a||²+||b||²+||r||² − U − Z².
```
The old local constraint is r_i≡z_i+a_i+b_i mod 4. Write w_i=z_i r_i. If w_i≡3 mod 4 at least one even residual has squared size ≥4. For every odd integer w,
```
w² + 4·[w≡3 mod 4] ≥ 3−2w.
```
Hence the total residual energy H is at least 3N−2 z^T r. But (A+8I)²=15(A+8I)+J gives z^T r=(||r||²−Z²)/15≤(H−Z²)/15. It follows that 17H≥45N+2Z². This closes one gap in the old norm estimate: when r_i≈z_i suppresses local cost, it raises the signed linear correlation and therefore forces larger squared norm globally.

Combine the resulting lower bound for M with the two existing bounds M≥Z²/50 and M≥(N+128|Z|−Z²−U)/15. After using the common, slightly weaker subtraction U/15, the smallest permitted additive bonuses in M are 288 for Z≡0 mod 4, and 295⅓ for Z≡2 mod 4. These numbers follow by minimizing the maximum of three quadratics over the finite possible even |Z|. The shore sizes give Z≡−N+2(u+v) mod 4 for u=N/2−s, v=N/2−t.

## Keep the mixing defect for a mixed pair of bad cuts

For cell sizes a₀,b₀,c₀,d₀ in the two-cut table, put f(j)=j(1−j/N). In the diagonal mixing bound for A+I/2, using AM–GM discards an extra nonnegative quantity:
```
(15/4) [(sqrt f(a₀)−sqrt f(d₀))² + (sqrt f(b₀)−sqrt f(c₀))²].
```
The squared sum of the two roots in either denominator is at most N. Using f(a₀)−f(d₀)=(a₀−d₀)(1−(a₀+d₀)/N), and the analogous formula on the other diagonal, gives an extra lower bound on B of
```
15/(64N) · [(X+Y)²(1−Z/N)²+(X−Y)²(1+Z/N)²].
```
For |Z|≤N/8 this is at least 735U/(2048N). For |Z|>N/8 the plain spectral Z² term already contributes more than 65N/512. Thus the minimum of these two expressions is available uniformly, on top of the baseline 35N/8−50U/(8N). This correction is useful for mixed violations of the expansion and the large-shore floor.

## Exact shore check

If both factors fail a bound, select one violating cut from each, in either mode. Every common-crossing edge is paid at least once. A 29-factor cut has parity s mod 2 and is at least s(1430−s)/65 by the full graph's Laplacian bound and degree 28 of the deleted factor. Take the maximum cut size of that parity that would violate either desired bound. The following exact integer check scans 123,256 permitted shore-size pairs; the minimum excess of the lower bound for common crossings over the sum of those cut budgets is two, at the balanced pair. The factor that succeeds therefore satisfies both claims. This is a statement about one choice of factor; it does not require both to attain these margins.

```js
const check = (R,K)=>{
 const N=3250,ex=[Infinity,Infinity];
 for(let T=0;T<=N;T+=2){const m=Math.max(255*T*T,850*(N+128*T-T*T),50*(45*N-15*T*T)),e=T%4/2;ex[e]=Math.min(ex[e],m)}
 let tested=0,min=Infinity,args=[];
 const cap=s=>{let q=Math.max(Math.floor((R*s-1)/1625),s>=301?K-1:-1);return q-((q-s)&1)};
 for(let s=1;s<=1625;s++){const x=cap(s);if(65*x<s*(1430-s))continue;
 for(let t=s;t<=1625;t++){const y=cap(t);if(65*y<t*(1430-t))continue;const u=1625-s,v=1625-t,U=4*(u*u+v*v);
 const a=Math.ceil(((35*N+50)*N-50*U)/(8*N));
 const b=Math.ceil((35*N*12750+ex[(1+u+v)%2]-850*U)/(8*12750));
 const am=Math.ceil((35*N*N*2048-50*U*2048+Math.min(5880*U,2080*N*N))/(8*N*2048)); const slack=Math.max(a,b,am)-x-y;tested++;
 if(slack<min){min=slack;args=[s,t,x,y,a,b]}
 }}return {R,K,tested,min,args,ex};
};
const r=check(7129,5229);
if(r.tested!==123256||r.min!==2)throw Error(JSON.stringify(r));
```

Moore-57 existence remains open, and the known exact physical decoder budget does not change.
