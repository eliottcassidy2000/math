# Rule 30: the complete early-offset ledger is a reversible two-rim transform

Extend [Abel's exact first-two-offset ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/b57473c5e3a26128535a0905fea32211d13c1825/abstract-concepts/rule30-fixed-impulse-two-offset-early-source-ledger.md) to every offset 0≤δ<M. All arithmetic is over F₂. Let u be the fixed Rule 30 impulse and L=1+X+X⁻¹. At time M, define w_j=u_M(−M+j)+u_M(M−j) for 0≤j<M, and W(z)=Σ w_j z^j. For dyadic M and positive m,n of opposite 2-adic-valuation parity, compare the stationary center at Mm+δ and Mn+δ. The contrast from all source rows a<M, after subtracting the inherited impulse, is
```
C_δ = [z^δ] (1+z+z²)^δ W(z).
```
It is independent of m,n beyond that parity. The map on truncated vectors C↔W is triangular with diagonal 1, so the entire early ledger captures precisely the XOR of the named rims, neither more nor less.

## Identity and inverse

By the telescoping propagation identity, the first M sources propagate exactly as row u_M minus the inherited impulse. The inherited impulse has the same center value at the paired times: L^(Mm)=L(X^M)^m, and δ<M isolates its constant coarse coefficient, always 1. Factor the propagated row as L(X^M)^(m−1) L^δ u_M. Its radius is M+δ<2M, so the only contributing coarse addresses are 0,+1,−1. The zero address cancels. The paired contrast at each of ±1 is one by the Rule 150 clock in Abel's note. A site j cells in from an edge gets sent to its own edge by the displacement-j coefficient in L^δ; the reflected site has the same coefficient. This yields exactly the displayed coefficient.

Writing A(z)=1+z+z² and g=t A(g), the finite transform is the truncation of
```
C(t) = W(g)/(1+t),
W(z) = (1+z/A(z)) C(z/A(z)).
```
Indeed C is the constant-term sum of W(z)/(1−tA(z)/z). Formal substitution z=g(t) gives the residue W(g)/(1−tA'(g)); here A'=1. Equivalently the constant-term substitution z/A(z)=y, whose Jacobian is a unit, gives the same identity without characteristic-zero division. Consequently the full formal-series transform preserves algebraicity in both directions. The individual reflected rims are not recoverable from these early center comparisons.

For any proposed eventual period p, choose m,n as in Abel's note and sufficiently large M divisible by p's power of two. Then the later sources must reproduce **all M entries of this vector**, not just (1,0) at offsets 1,2. The assertion does not preclude such reproduction and does not solve the prize.

## Replay

```js
function verify(){

const N=520,O=N+2,W=2*O+1;
const u=[new Uint8Array(W)],L=[new Uint8Array(W)];u[0][O]=L[0][O]=1;
for(let t=1;t<=N;t++){
 const a=new Uint8Array(W),b=new Uint8Array(W),x=u[t-1],y=L[t-1];
 for(let i=O-t;i<=O+t;i++){a[i]=x[i-1]^(x[i]|x[i+1]);b[i]=y[i-1]^y[i]^y[i+1];}
 u.push(a);L.push(b);
}
function layer(a,t){let v=0;for(let i=-a;i<=a;i++)v^=(u[a][O+i]&u[a][O+i+1])&L[t-a-1][O-i];return v;}
function par(m){let n=0;while(!(m&1)){n^=1;m>>=1;}return n;}
let tests=0;
for(const M of [4,8,16,32,64])for(const m of [1,2,3,4,6])for(const n of [1,2,3,4,6])if(par(m)!==par(n))
 for(let d=0;d<M;d++){
  let observed=0, predicted=0;
  for(let a=0;a<M;a++)observed^=layer(a,M*m+d)^layer(a,M*n+d);
  for(let j=0;j<=d;j++)predicted^=(u[M][O-M+j]^u[M][O+M-j])&L[d][O+j];
  if(observed!==predicted)throw [M,m,n,d,observed,predicted];
  tests++;
 }
return tests;
}
if(verify()!==1488) throw Error("incorrect audit size");
```
