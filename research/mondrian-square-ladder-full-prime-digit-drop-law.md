# The full prime-digit drop law for a fixed Mondrian square ladder

This counts stages of the [usual alternating Mondrian square ladder](https://github.com/eliottcassidy2000/math/blob/86b885fc951db3f3d24b1081f48cb1ec3781d1e9/research/mondrian-square-strip-ladder-minimum-normalized-side.md), not different layouts or the least side over all squares with a given number of pieces. The [first deepest drop](https://github.com/eliottcassidy2000/math/blob/0be0fcd3b8ca90651707d4153500c751122e66e4/research/mondrian-square-ladder-first-maximum-prime-power-drop.md) is known. Here we count **all** drops in a complete prime-power block.

Fix prime p>24 and J≥1. In the integer interval [p^J,p^(J+1)), let D=J−v_p(M_n), the number of p-digits saved by normalizing the current drawing rather than keeping the common grid. Put c=(p−1)/2 and e=(p+1)/2. For L≥1 define a polynomial

    F_L(z) = (c, c z) [[e, c z], [c, e z]]^(L−1) (1,1)^T.

**Exact law.** For each L=1,…,J and k=0,…,L, add (p−1)[z^k]F_L(z) stages to D=min(k,L−k). In addition add p−1 stages to D=0. In particular, the number of drawings that still require **all J digits** is

    (p−1)(2e^J−1),  out of  (p−1)p^J.

For p=29 and J=2, there are **10,976** one-digit drops (of **23,548** drawings). For p=29 and J=4 there are **6,925,856** two-digit drops (of **19,803,868** drawings). These are integer counts, not estimates from treating the parity bits as independent.

## Proof: exact multiplicity of each parity word

Let t=v_p(n), let m be the largest odd integer ≤n, and let F_j be the parity of floor(m/p^j). By the stagewise formula, with b=Σ_{j=1}^J F_j,
    
    v_p(M_n) = max(b, J+t−b).

The cited formula uses J−1 at n=p^J, but there b=t=J and the same maximum is J, so replacing it by J gives the correct value at that endpoint too.

The interval breaks into pairs (m,m+1), since both power endpoints are odd. If n is odd, the t trailing base-p digits of m are zero, and the digit at t is nonzero. If n is even, those t digits of m are p−1 and the digit at t is not p−1. Both sets of trailing digits are even, so F_j=1 for 1≤j≤t. Write L=J−t and k for the number of ones among the remaining L parities. Then b=t+k and D=min(k,L−k).

If t<J, the top digit of m (index J) is in 1,…,p−1, with c choices for either parity. Each digit down through index t+1 has e choices to keep the parity unchanged and c choices to change it, since p is odd and F_j is the parity of the sum of digits at indices j and above. At index t the requirement m odd determines one digit parity. There are c choices on the odd n rail (digits 1,…,p−1) and c on the even n rail (digits 0,…,p−2), for a factor p−1. This gives exactly the stated transfer polynomial, with z marking ones. If t=J there are p−1 multiples of p^J in the interval; all have D=0.

The terms k=0,L correspond to the two constant words and contribute 2c e^(L−1)(p−1) for each L. Summing the geometric progression and adding the t=J term gives (p−1)(2e^J−1).

**Typical loss.** Conditional on t<J, the upper parity bits are a stationary fair two-state Markov chain, with persistence e/p. Thus their covariance at separation d is p^(−d)/4. In particular

    Var(k | t) = L/4 + (1/2) Σ_{d=1}^{L−1} (L−d)p^(−d)
               ≤ L(p+1)/(4(p−1)).

Consequently D/J tends in probability to 1/2 at fixed p as J grows. Indeed conditional mean k is L/2 and D=L/2−|k−L/2|. The exact count above at each t<J is (p−1)^2 p^(J−t−1), and the final t=J count is p−1, so P(t≥s)=p^(−s) for 0≤s≤J. Chebyshev and that tail prove the claim. Keeping the old peak is exponentially rare, but having the *exact* maximal drop is a different question from being within a small relative error of half.

## Independent replay of the stagewise formula

```js
function formula(p,J){
  const B=BigInt(p), c=(B-1n)/2n, e=c+1n;
  const out=Array(J+1).fill(0n);
  out[0]+=B-1n; // v_p(n)=J
  for(let L=1;L<=J;L++){
    let u=[c,0n], v=[0n,c];
    for(let ell=1;ell<L;ell++){
      const U=Array(ell+2).fill(0n),V=U.slice();
      for(let k=0;k<=ell;k++){
        U[k]+=e*u[k]+c*v[k]; V[k+1]+=c*u[k]+e*v[k];
      }
      u=U; v=V;
    }
    for(let k=0;k<=L;k++) out[Math.min(k,L-k)]+=(B-1n)*(u[k]+v[k]);
  }
  if(out[0] !== (B-1n)*(2n*e**BigInt(J)-1n)) throw Error("peak");
  return out.join(",");
}
function direct(p,J){
  const a=Array(J+1).fill(0);
  const P=p**J;
  for(let n=P;n<P*p;n++){
    let b=0,q=n-(n%2===0),t=0,y=n;
    while((q=Math.floor(q/p)))b+=q%2;
    while(y%p===0){t++;y/=p;}
    const v=Math.max(b,(n===P?J-1:J)+t-b);
    a[J-v]++;
  }
  return a.join(",");
}
for(const p of [29,31,37])for(let J=1;J<=3;J++)
  if(formula(p,J)!==direct(p,J))throw Error(p+","+J);
if(formula(29,2)!=="12572,10976,0")throw Error("29 squared");
```
