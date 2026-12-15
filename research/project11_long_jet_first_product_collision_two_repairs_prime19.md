# The first Witt long-jet product collision has a second repair and a prime-19 exception

In the [long-jet simplex calculation](https://github.com/eliottcassidy2000/math/blob/513468f275f608815d2114f47d288d0a5a473c14/research/project11-long-jet-product-support-simplex.md), the first colliding products are A³ and E³B² at order 6p+3, where E=C₁, A=C₃−C₂, B=C₄−C₃ and C_i are the Witt coordinates of [z]−[1] on the third-frame Teichmüller slice. The two coefficients immediately after this collision are not arbitrary. There is a second legal product in the same small simplex that cancels the first repair:
```
D = A³ + E³ B²/24,
V = D + E² A³/120.
```
For p≥7, D starts at degree 6p+5 with coefficient −1/(24²·2880). For p≥11 and p≠19, V starts at degree 6p+7 with coefficient 19/(24²·7257600). At **p=19**, the exact next degree of V is 6p+9, with coefficient −1/(24²·17418240). All degrees asserted are below p² in their respective ranges. This is for the actual Witt operation on the specialized curve, not an assertion about the full capped source product.

## Proof: the local series is a log of a hyperbolic sine quotient

Use the [integral ghost recurrence](https://github.com/eliottcassidy2000/math/blob/b0fc51097f35bc1710ceeaa7489e4c6bf7edb79d/research/project11-teichmuller-third-frame-exact-long-jet-rank.md):
```
B_i^raw = [z^(p^i)−1−(z−1)^(p^i)]/p^i,
C_i = B_i^raw − C_(i−1)^p/p  modulo degrees ≥p², i≥2.
```
Let T=−log(1−z) and H=T/z; only finitely many low rational coefficients of these series are used, in orders below p. For 1≤j<p, the raw coefficient at p+j is −1/j modulo p. Since C₁=−zH at the low orders, expansion of H^p/p gives
```
[z^(p+j)](C₂−C₁) = [z^j] log((1−z)H).
```
At degrees 2p+j with 1≤j<p, the raw B₃^raw−B₂^raw difference is zero modulo p. The difference of the divided powers gives one factor C₂−C₁ times C₁^(p−1); terms with two such factors only begin at 3p. At degree 2p itself the raw term −1/2 cancels the constant arriving from that expression, exactly as in the linear jet calculation. Using C₁^p≡−z^p through the needed low window yields
```
A/z^(2p) = 1/2 + log(H)/E
         = log(2 sinh(T/2)/T)/T
         = T/24 − T³/2880 + T⁵/181440 − T⁷/9676800 + …
```
through degree 7 of the normalized series when p≥11 (through degree 3 suffices at p≥7). The middle equality follows from z=1−exp(−T), so log H=T/2−log(2 sinh(T/2)/T). The expansion is only a low rational jet, not an analytic identification of full characteristic-p power series.

For B, the raw B₄^raw−B₃^raw difference vanishes below p². One copy of A in the divided-power difference gives B=−A C₂^(p−1) through the required window; terms with at least two copies have order ≥5p. Replacing C₂ by E in this factor changes only relative degrees ≥p. Also E^(2p) agrees with z^(2p) through relative degree <p. Consequently, after the common factor A² z^(2p), the displayed collision D reads
```
−T³/2880 + T⁵/181440 − T⁷/9676800 + …
```
and V adds T² times the normalized A-series divided by 120. Its T³ term cancels and the next two odd coefficients become 19/7257600 and −1/17418240. As T=z+O(z²) and the leading coefficient of A is 1/24, these give the asserted orders and coefficients. In particular the missing order at 19 is an arithmetic cancellation in a named coefficient, not a loss of dimension in the preceding linear jet list.

Useful comparisons: [Weil's rational logarithmic cancellation packet](https://github.com/eliottcassidy2000/math/blob/bd4dbbf40a9323392b7af804315ce789a1ec0221/research/project11_short_shear_logarithmic_pade_rank_and_scale_jet_20261215.md) controls a different, shorter window; the [pentagonal Fibonacci carry](https://github.com/eliottcassidy2000/math/blob/614f62cc312ae8c0c258292e6e9f8c839e81af98/research/project11_pentagonal_witt_carry_is_fibonacci_quotient.md) gives another named prime-dependent cancellation on a cyclotomic specialization; and the [Witt forced-factor return board](https://github.com/eliottcassidy2000/math/blob/8c2c598560a66c27c0a7fe8d1eab53130c96835a/research/project11_odd_return_boards_exact_forced_axis_removal.md) explains why recovering a coefficient does not by itself impose the upstream membership test.

## Replay

The exact ghost replay checks both asserted cancellations and the exceptional prime. In the first loop the degree cut is 6p+5; in the second it is 6p+9, with p≥11.
```js
function test(p) {
  const P=BigInt(p), L=6*p+5;
  function norm(v,m){return (v%m+m)%m;}
  function add(a,b,m){return a.map((x,i)=>norm(x+b[i],m));}
  function mul(a,b,m){const w=Array(L+1).fill(0n);for(let i=0;i<=L;i++)if(a[i])for(let j=0;i+j<=L;j++)if(b[j])w[i+j]=norm(w[i+j]+a[i]*b[j],m);return w;}
  function pw(a,k,m){let w=Array(L+1).fill(0n);w[0]=1n;while(k){if(k%2)w=mul(w,a,m);a=mul(a,a,m);k>>=1;}return w;}
  function inv(a){return pw([norm(a,P),...Array(L).fill(0n)],p-2,P)[0];}
  const C=[];
  for(let i=1;i<=4;i++){const S=P**BigInt(i),m=P**BigInt(5-i),m0=S*m,w=Array(L+1).fill(0n);
    let b=1n;for(let k=1;k<=L&&BigInt(k)<S;k++){b=b*(S-BigInt(k)+1n)/BigInt(k);w[k]=(k%2?-b:b);}
    const v=i>1?pw(C[i-1],p,m0):null;
    C[i]=w.map((x,k)=>{const y=norm(x-(v?S/P*v[k]:0n),m0);if(y%S)throw Error("ghost");return y/S;});
  }
  const sub=(a,b)=>add(a,b.map(x=>-x),P),E=C[1].map(x=>x%P),A=sub(C[3],C[2]),B=sub(C[4],C[3]);
  const T=add(pw(A,3,P),mul(pw(E,3,P),pw(B,2,P),P).map(x=>x*inv(24n)),P);
  if(T.findIndex(x=>x!==0n)!==L||T[L]!==norm(-inv(1658880n),P))throw Error("collision at "+p+" "+T.findIndex(x=>x!==0n)+" "+T[L]);
  return {p,order:L,lead:Number(T[L])};
}
console.log([7,11,13,17,19,23].map(test));
{
function test(p) {
  const P=BigInt(p), L=6*p+9;
  function norm(v,m){return (v%m+m)%m;}
  function add(a,b,m){return a.map((x,i)=>norm(x+b[i],m));}
  function mul(a,b,m){const w=Array(L+1).fill(0n);for(let i=0;i<=L;i++)if(a[i])for(let j=0;i+j<=L;j++)if(b[j])w[i+j]=norm(w[i+j]+a[i]*b[j],m);return w;}
  function pw(a,k,m){let w=Array(L+1).fill(0n);w[0]=1n;while(k){if(k%2)w=mul(w,a,m);a=mul(a,a,m);k>>=1;}return w;}
  function inv(a){return pw([norm(a,P),...Array(L).fill(0n)],p-2,P)[0];}
  const C=[];
  for(let i=1;i<=4;i++){const S=P**BigInt(i),m=P**BigInt(5-i),m0=S*m,w=Array(L+1).fill(0n);
    let b=1n;for(let k=1;k<=L&&BigInt(k)<S;k++){b=b*(S-BigInt(k)+1n)/BigInt(k);w[k]=(k%2?-b:b);}
    const v=i>1?pw(C[i-1],p,m0):null;
    C[i]=w.map((x,k)=>{const y=norm(x-(v?S/P*v[k]:0n),m0);if(y%S)throw Error("ghost");return y/S;});
  }
  const sub=(a,b)=>add(a,b.map(x=>-x),P),E=C[1].map(x=>x%P),A=sub(C[3],C[2]),B=sub(C[4],C[3]);
  const T=add(pw(A,3,P),mul(pw(E,3,P),pw(B,2,P),P).map(x=>x*inv(24n)),P);
  const U=add(T,mul(pw(E,2,P),pw(A,3,P),P).map(x=>x*inv(120n)),P);const i=U.findIndex(x=>x!==0n);const expected=p===19?6*p+9:6*p+7, coeff=p===19?-inv(17418240n)*inv(576n):19n*inv(7257600n)*inv(576n);if(i!==expected||U[i]!==norm(coeff,P))throw Error('second repair');return {p,order:i,lead:Number(U[i])};
}
console.log([11,13,17,19,23,29].map(test));
}
```
