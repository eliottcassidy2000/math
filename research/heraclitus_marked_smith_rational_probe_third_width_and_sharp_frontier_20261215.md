# The third sharp width for rational Smith probes, and the probe-2 frontier through width 14

[Lagrange's first two widths](https://github.com/eliottcassidy2000/math/blob/4b9c3a29095f6abbf82b51a29a8a6b5d10de52ae/research/marked-smith-positive-rational-bank-first-two-sharp-widths.md) start with the primitive divisibility factor P₀=(x−1)^h ∏(b_i x−a_i), with h≥1, for integer exponent spectra with matched moments and prescribed positive rational reads. Write D=deg P₀, and write c for the absolute coefficient sequence of P₀, padded by zeros. With **width at most D+2**, the exact reduced collision rank is
```
    min( max_i c_i,  ½ Σ_i |c_i−2c_(i−1)+c_(i−2)| ).
```
When the second expression strictly improves on max c_i, the unique optimal quotient is (x+1)² up to sign (and common shift of the full bank). This applies to the same more general primitive factors with only positive real roots and a root at 1.

## Proof: use a coefficient after taking a prefix

As in the earlier result, the collision rank is half the L1 coefficient norm of P₀Q, and the degree of Q is at most two. Replace x with −x and ignore a global sign so P₀ becomes C(x)=Σc_i x^i. Put S=C(1), M=max c_i. Evaluation at 1 rules out any quotient with Q(−1)≠0 from beating S/2≥M: the first inequality is the norm bound, and the second follows from the (1+x) factor in C. Thus it suffices to consider
```
    Q(−x)=(1−x)(r−t x),   r,t ∈ Z.
```
Every coefficient of C(x)(r−tx) is the sum of a prefix of the coefficients of the full difference after substitution. An individual prefix has absolute value at most half the L1 norm (the total coefficient sum is zero). Therefore the rank is at least max_i |r c_i−t c_(i−1)|. If r,t are unequal with the same weak sign, look where the coefficient multiplied by the larger magnitude achieves M; the other coefficient is at most M. This gives at least |r−t|M≥M. If r,t have opposite strict signs their contributions add, again giving at least M. If r=t, we have a nonzero integer multiple of C(x)(1−x)². This gives exactly the second candidate at |r|=1. The first candidate can always be reached with the degree-one quotient x+1. If the second wins strictly, the argument also proves uniqueness up to sign. The bound with a *width cap* permits a smaller-span witness when the first candidate wins.

## Probe 2, with moments 0 through 5 fixed

Here C=(1+x)^6(2+x). At widths 7 and 8 the published ranks are 96 and 55. At width 9 the displayed formula gives 46, since c=(2,13,36,55,50,27,8,1) and its second-difference L1 norm is 92. The exact continuation for width caps is:

| Width cap | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| First reduced rank | 96 | 55 | 46 | 33 | 29 | 29 | 28 | 25 |

The width-12 plateau is literal: all optimal quotients there are the width-11 optimum and its translates, up to sign. These bounded-width values do not replace [the unrestricted rank-14 result](https://github.com/eliottcassidy2000/math/blob/12fbff3a69669e4f89ea45b232fc74bfda0a1de8/research/marked-smith-sixth-rational-probe-exact-unrestricted-cutoff.md).

The exact finite verifier below is complete, not a scan of plausible small quotients. At every width under consideration we have an incumbent U≤55<96. Thus only Q(−x)=(1−x)R(x) can achieve rank ≤U. All coefficients of CR are prefixes, so each is in [−U,U]. Select a nonsingular square minor of the convolution map from coefficients of R to those prefixes. Its exact adjugate gives a separate ceiling-free integer bound for each coefficient of R (floor of U times the absolute row sum of the inverse). Recursion enumerates those integers and prunes only if the absolute contribution of every still-unassigned coefficient cannot bring a prefix within [−current best,current best]. It then directly computes half the L1 norm of (1−x)CR. The reported tuples are the coefficients of R, with a positive first nonzero coefficient. Each candidate is a literal integer collision polynomial.

[Gauss’s one-phase realization](https://github.com/eliottcassidy2000/math/blob/28d3cd796e5aa2ecb6a99b8ead6c998bf0359a8b/research/marked-smith-arbitrary-exponent-lists-common-number-field.md) also realizes these probe-2 examples at the same rank in one number field, because the first moments agree. This does not impose Smith conditions at other powers or identify the actual Project 11 quotient. The prefix argument is a signed-boundary counterpart to [the archive’s exact rank gap after shared exponents are removed](https://github.com/eliottcassidy2000/math/blob/5f0957d0147cfb14c067ff5299c84d469cc8ac16/research/heraclitus_marked_smith_rational_probe_known_moments_sharp_rank_20261215.md), but prices width rather than unrestricted mass.

```js
const C=[2,13,36,55,50,27,8,1];
const A=x=>x<0n?-x:x;
function det(M){
 if(!M.length)return 1n;
 return M[0].reduce((s,x,i)=>s+(i%2?-1n:1n)*BigInt(x)*det(M.slice(1).map(row=>row.filter((_,j)=>i!==j))),0n);
}
function solve(dim,U){
 const n=C.length+dim-1;
 const rows=Array.from({length:n},(_,i)=>Array.from({length:dim},(_,j)=>C[i-j]??0));
 let bestWindow=null;
 for(let t=0;t<=n-dim;t++){
  const f=rows.slice(t,t+dim), den=A(det(f));
  if(!den)continue;
  const caps=Array.from({length:dim},(_,i)=>Number(BigInt(U)*Array.from({length:dim},(_,j)=>A(det(f.filter((_,k)=>k!==j).map(row=>row.filter((_,l)=>l!==i))))).reduce((s,x)=>s+x,0n)/den));
  let box=caps.reduce((p,c)=>p*(2*c+1),1);
  if(!bestWindow||box<bestWindow.box)bestWindow={t,caps,box};
 }
 const {t,caps}=bestWindow;
 let best=U,witnesses=[],nodes=0;const r=Array(dim).fill(0), now=Array(n).fill(0);
 const tail=rows.map(row=>Array.from({length:dim+1},(_,i)=>row.slice(i).reduce((s,x,j)=>s+x*caps[i+j],0)));
 function go(j,started){
  nodes++;
  if(j===dim){
   if(!started)return;
   const cost=now.concat(0).reduce((s,x,i)=>s+Math.abs(x-(now[i-1]??0)),0)/2;
   if(cost>best)return;
   if(cost<best){best=cost;witnesses=[];} witnesses.push([...r]);return;
  }
  let lo=started?-caps[j]:0, hi=caps[j];
  for(let i=0;i<n;i++){
   let c=rows[i][j], margin=tail[i][j+1]+best;
   if(!c){if(Math.abs(now[i])>margin)return;continue;}
   lo=Math.max(lo,Math.ceil((-margin-now[i])/c));
   hi=Math.min(hi,Math.floor((margin-now[i])/c));
  }
  for(let x=lo;x<=hi;x++){
   r[j]=x;for(let i=0;i<n;i++)now[i]+=x*rows[i][j];
   go(j+1,started||x!==0);
   for(let i=0;i<n;i++)now[i]-=x*rows[i][j];
  }
 }
 go(0,false);return {width:7+dim,t,caps,best,witnesses,nodes};
}
let U=55;
for(let d=2;d<=7;d++){const res=solve(d,U);console.log(res);U=res.best;}
```
