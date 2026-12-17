# Universal positive Pascal banks: exact minimum at every order

The previous [order-64 certificate](https://github.com/eliottcassidy2000/math/blob/a6cf2b77936e066b334c1d687a0f7f06f9a1dc04/research/gilbreath-positive-pascal-banks-orders-through-64.md) and [Heraclitus's all-order reduction and order-128 certificate](https://github.com/eliottcassidy2000/math/blob/b91fa89df5fff72a0d6a280c3ffbf72021efc97c/research/heraclitus-gilbreath-universal-offsets-all-order-reduction-minima-128.md) can be combined to remove the order cap. The new step is one uniform growth inequality, applied both to the candidate and to each column of the inverse slack matrix. This is still a preselection bank, not prime occurrence or the leading Gilbreath conjecture.

## Formulation

For increasing positive integer coordinates x_j, with x_0=0, use Heraclitus's all-order reduction: the universal order-r constraint at j≥r is the scalar x_j≥F_r(x_(j−1)), where
```
A_r(z)=Σ_(i=0)^(r−2) (−1)^(r−i+1) binom(r,i) z_i,
B_r=1+A_r(X),   F_r(t)=rt+B_r.
```
For the unrestricted candidate X, use X_0=0, X_1=1, X_2=3, and X_j=(j−1) X_(j−1)+B_(j−1) for j≥3. At any maximum order R≥2, use this candidate through j=R+1 and then continue with F_R. R=1 is just X_j=j.

## A uniform growth bound

Let z be either X or any column of the inverse triangular slack system for the unrestricted prefix. Put z_0=0. The column for slack h has z_j=0 for j<h and the new source 1 at j=h. At j≥3 the recursion is
```
z_j=(j−1)z_(j−1)+A_(j−1)(z)+e_j,
```
where e_j=1 for X and e_j=1_{j=h} for a column. The base replay below checks nonnegativity, positivity after a column starts, and z_i≥(i−2)z_(i−1) through i=8. These imply z_i≥(i/3)z_(i−1) in that range (i=1,2 directly). In the alternating sum A_r, successive absolute terms grow whenever z_i≥(i/3)z_(i−1), because i≤r−2 and the binomial ratio needed is i/(r−i+1)≤i/3. Its last sign is negative. Thus
```
−binom(r,2)z_(r−2) ≤ A_r(z) ≤ 0,
A_r(z) ≤ −binom(r,2)z_(r−2) + binom(r,3)z_(r−3)  (r≥3).
```
At j≥9 the first bound gives z_j≥(j−2)z_(j−1): indeed z_(j−1)≥(j−3)(j−4)z_(j−3)≥binom(j−1,2)z_(j−3). The last inequality is true for every j≥9. This closes the induction and proves positivity once each column has started.

## Feasibility: consecutive lines cross between their own sites

For r≥3 set T_r=B_(r−1)−B_r. We claim X_(r−1)≤T_r≤X_r. The base replay checks r=3,…,9. For r≥10, the alternating bounds and the growth result give
```
T_r ≥ [binom(r,2)−(binom(r,3)+binom(r−1,2))/(r−4)] X_(r−2)
    ≥ (r−1)X_(r−2) ≥ X_(r−1),
T_r ≤ binom(r,2) X_(r−2) ≤ (r−2)(r−3)X_(r−2) ≤ X_r.
```
For the first line, the square bracket equals (r−1)(2r−1)(r−6)/(6(r−4))≥r−1. Also X_(r−1)≤(r−2)X_(r−2)+1, since A_(r−2)≤0, and X_(r−2)≥1. The order-two line dominates order one at positive sites. Now F_r(t)−F_(r−1)(t)=t−T_r. At the prefix step j≥3, all lines through j−1 are ordered up at t=X_(j−1), and the newly eligible j-line is no larger. In particular the chosen line is feasible. On the capped tail the cap-R line dominates all smaller lines once t≥X_R. It keeps the sequence increasing since F_R(X_R)=X_(R+1)>X_R and the slope is R≥2.

## Minimality: all selected slacks have positive influence

In the prefix, every coefficient of a slack at or before the current site is positive by the growth induction. For an old column z and R≥10 the first tail increment is
```
(R−1)z_(R+1)+A_R(z) ≥ (R−1)z_(R+1)−binom(R,2)z_(R−2) ≥ 0,
```
since the three prefix growth steps already give z_(R+1)≥binom(R,2) z_(R−2). For R=2,…,9 check the first increment directly below. From there old-column differences scale by R, and a new column after R+1 starts at one and scales by R. Thus all influences remain positive. A feasible competitor has nonnegative slacks in this system, so every site is at least the candidate and equality at the final site forces the entire prefix to coincide. Both feasibility and unique optimality now hold at **every** maximum order and every length.

## Small base replay

```js
function bin(n,k){let v=1n; for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i); return v;}
function A(r,z){let v=0n;for(let i=0;i<=r-2;i++)v+=bin(r,i)*((r-i)%2?1n:-1n)*(z[i]??0n);return v;}
function check(x){if(!x)throw Error("base certificate");}
const X=[0n,1n,3n], W=[[0n],[0n,1n],[0n,2n,1n]];
const col=h=>W.map(w=>w[h]??0n);
for(let j=3;j<=10;j++){
 const r=j-1; X[j]=BigInt(r)*X[j-1]+A(r,X)+1n;
 const w=[0n];
 for(let h=1;h<=j;h++){
  const c=col(h);w[h]=BigInt(r)*(c[j-1]??0n)+A(r,c)+BigInt(h===j);
  check(w[h]>0n&&w[h]>=BigInt(j-2)*(c[j-1]??0n));
 }
 W.push(w);
 check(X[j]>=BigInt(j-2)*X[j-1]);
}
for(let r=3;r<=9;r++){
 const T=A(r-1,X)-A(r,X);
 check(X[r-1]<=T&&T<=X[r]);
}
for(let r=2;r<=9;r++)for(let h=1;h<=r+1;h++){
 const c=col(h);
 check(BigInt(r-1)*c[r+1]+A(r,c)>=0n);
}
```
