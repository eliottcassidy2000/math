# A positive-density range of exact balance for complete parity layers

**Proved.** Let r≥3 nonempty labeled-port layers have total width n. Choose a uniform k-set, k≥r with k≡r mod 2. The unique unordered width profile maximizing the chance of odd occupancy in every layer is exactly balanced whenever

    n−1 > 12(r+1)(k−r).

In particular every fixed r has a genuine positive-density balance range, k/n<1/[12(r+1)] with a fixed margin. This extends [Kaczynski's fixed-k theorem](https://github.com/eliottcassidy2000/math/commit/868ebb9ab398867febb928f496b77783f61a8d2d), rather than extrapolating its fixed-degree errors to growing k. A slightly sharper finite criterion is given below; neither threshold is claimed sharp.

## Absorb the signed factor into one macroscopic odd projection

Write P_u(z)=((1+z)^u−(1−z)^u)/2. The number of accepted k-sets is [z^k]∏P_w. Choose a largest width a and a smallest width b with a−b≥2. The exact one-unit transfer toward equality has difference

    [z^(k−1)] (1−z²)^b P_(a−b−1)(z) ∏_(remaining r−2 widths w) P_w(z).

This is the signed transfer identity from the fixed-k result. Call the r−1 odd factors on the right the auxiliary list. It has total width n−2b−1. Its largest width u satisfies u≥b because r≥3 provides at least one unchanged width, and (r−1)u≥n−2b−1. Together these give

    u≥U:=ceil((n−1)/(r+1)),     M:=u+2b≤3u.

Absorb the whole factor (1−z²)^b into P_u. Its odd coefficient of degree j is the coefficient of z^j in (1+z)^(u+b)(1−z)^b, a Krawtchouk coefficient with population M and signed difference u. Its even coefficients are zero. We need positivity only for odd j≤k−r+1, because the r−2 remaining auxiliary factors each spend at least one degree.

## A finite Jacobi certificate instead of a fixed-degree expansion

Define the monic polynomial A_j(v)=j![z^j](1+z)^((M+v)/2)(1−z)^((M−v)/2). The generating function has logarithmic derivative (v−Mz)/(1−z²). Therefore

    A_0=1, A_1=v, A_(j+1)=v A_j−j(M−j+1)A_(j−1).

For j≤M+1 this is the characteristic polynomial of the j-by-j symmetric tridiagonal matrix with zero diagonal and off-diagonals √(i(M−i+1)), i=1,…,j−1, by expansion along the last row. In particular the largest zero is at most twice the largest off-diagonal entry (maximum absolute row sum). Put T=k−r. For j−1≤T the entries are bounded by √(TM); thus u²>4TM makes every required odd coefficient strictly positive. Since M≤3u, it suffices that 12T<u. The stated inequality guarantees 12T<U, and j≤T+1≤M+1 automatically. All other factors have nonnegative coefficients and positive linear coefficient. Taking degree k−r+1 in the absorbed factor and linear terms in every other factor gives a strictly positive contribution. Hence an unbalanced list cannot maximize. Repeated extreme transfers also give an improving route to balance.

The sharper readily checkable condition is

    0≤T≤U  and  4T(3U−T+1)<U².

Indeed this implies T<U/8 except for T=0, so i(M−i+1) is increasing for i≤T and is at most T(M−T+1). For u≥U the ratio 4T(3u−T+1)/u² is nonincreasing, by direct differentiation, making it strictly less than one. The proof works with variable r as well when the displayed finite conditions hold.

**Not Schur concavity.** It matters that the transfer uses the smallest width. At r=3, k=5 and widths (b+2,b,1) with b≥2, replacing the first two widths by (b+1,b+1) loses exactly b accepted subsets: the transfer polynomial is z³(1−z²)^b. Thus some smoothing moves hurt even within the regime where an extreme smoothing move always wins.

## First excess, k=r+2

Only degrees one and three of the absorbed factor are needed. The cubic coefficient is C(u,3)−bu, which is positive for u≥9 because b≤u and (u−1)(u−2)>6u. Therefore balance already holds whenever n≥8(r+1)+2. Combining this with the exact small census below gives the first n beyond which there are no exceptions for r=3,4,5,6:

| r | k | last n without a unique balanced optimum | first n from which balance always wins |
|---|---:|---:|---:|
| 3 | 5 | 27 | 28 |
| 4 | 6 | 23 | 24 |
| 5 | 7 | 24 | 25 |
| 6 | 8 | 26 (tie) | 27 |

The census checks every unordered positive width list through n=65 for these four k=r+2 cases, covering the entire remainder before the analytic cutoff. At (n,r,k)=(26,6,8) the balanced list (4,4,4,4,5,5) ties (4,4,4,4,4,6). At (27,3,5), the unique optimum is instead (8,8,11). Neither the two-layer sparse imbalance nor the centered Hermite-window result is being applied in this regime.

## Archive draws

- [Jacobi weights for triangle-rail walks](https://github.com/eliottcassidy2000/math/commit/d922bd034d2fc4294b36755dbbb8d71e4426259c) gets Hamilton counts from root spectral weights. Here a different Jacobi matrix is finite and its outer eigenvalue certifies the sign of a transfer, not a Hamilton-path count.
- [The Eisenstein runner covering routes](https://github.com/eliottcassidy2000/math/commit/b2849466d4a750a087ce49b87868e6166cce14b4) suggest isolating a symmetric spectral certificate from a geometric covering principle. The hexagonal torus analogy stays a prompt; the runner-to-plane metric reduction does not follow from this path-matrix bound.
- [Rule 30 sparse-mask propagation](https://github.com/eliottcassidy2000/math/commit/51d53a918a795b0118996088f12e48be067de137) separates a local sign-propagation step from global ambiguity. Here the exact negative transfer for the wrong pair is a parallel warning: a correct extreme move does not establish a global one-step monotonicity.

## Replay

The script compares 730,009 width profiles across the guaranteed range and adjoining controls, including the complete small census used above.

```js
function C(n,k){if(k<0||k>n)return 0n;let v=1n;for(let q=1;q<=k;q++)v=v*BigInt(n-q+1)/BigInt(q);return v;}
function *parts(n,r,lo=1,p=[]){if(r===1){if(n>=lo)yield p.concat(n);return;}for(let a=lo;a*r<=n;a++)yield*parts(n-a,r-1,a,p.concat(a));}
function score(w,k){
 let q=Array(k+1).fill(0n);q[0]=1n;
 for(const u of w){let z=Array(k+1).fill(0n);for(let i=1;i<=Math.min(k,u);i+=2){let a=C(u,i);for(let j=i;j<=k;j++)if(q[j-i])z[j]+=q[j-i]*a;}q=z;}return q[k];
}
function replay(){
 let profileChecks=0, upgrades=0, controls=0;
 const special=[];
 for(let r=3;r<=6;r++)for(let n=r;n<=65;n++){
  const all=[...parts(n,r)], base=Array.from({length:r},(_,i)=>Math.floor((n+i)/r));
  for(let k=r;k<=Math.min(n,r+12);k+=2){
   const u0=Math.ceil((n-1)/(r+1)),T=k-r;
   if(T>u0||4*T*(3*u0-T+1)>=u0*u0){
    if(!(T===2)&&!(r===3&&T===4&&n<=50))continue;
   }else upgrades++;
   let max=-1n,ties=[];const b=score(base,k);
   for(const w of all){const s=score(w,k);profileChecks++;if(s>max){max=s;ties=[w];}else if(s===max)ties.push(w);}
   const claimed=(T<=u0&&4*T*(3*u0-T+1)<u0*u0)||(T===2&&u0>=9);
   if(claimed&&(max!==b||ties.length!==1))throw Error(JSON.stringify([n,r,k]));
   if(k===r+2&&r<=6&&(!(max===b)||ties.length!==1))special.push([n,r,ties]);
   if(!claimed)controls++;
  }
 }
 const last={};for(const [n,r,w] of special)last[r]=[n,w];return {profileChecks,upgrades,controls,exceptions:special.length,last};
}
console.log(JSON.stringify(replay()));
```
