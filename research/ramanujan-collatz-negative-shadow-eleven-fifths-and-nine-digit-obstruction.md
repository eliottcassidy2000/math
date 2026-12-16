# More ternary lookahead really helps: an 11/5 shadow policy

Building on the [nine-digit 9/4 policy](https://github.com/eliottcassidy2000/math/blob/49eda4283f3d1a6a01c32f37106dd79e9a930901/research/collatz-negative-shadow-nine-digit-potential-nine-quarter-upper-bound.md) and the [minimum negative preimage reduction](https://github.com/eliottcassidy2000/math/blob/a7ab8a1fe0b38553e66cd0b6ef25a915e6d0f750/research/collatz-first-spill-exact-odd-budget-negative-tree-optimization.md), we get exact certificates in both directions. One inverse packet takes a unit N to (2^a N+1)/3, costs a, and must leave another unit.

* Ten ternary digits give L(h) <= (20h+55)/9 from 2, and (20h+78)/9 from every unit, using a<=20.
* Eleven digits give L(h) <= (11h+30)/5 from 2, and (11h+44)/5 from every unit, using a<=16.
* A policy with only nine current ternary digits cannot promise a uniform asymptotic rate better than 38/17, even with unlimited delay actions. This is a lower bound on the **online residue policy**, not on the existence of an efficient path when the full initial integer is known or on the fixed root 2.

## Two certificates from the same recursion

With p=3^r and q=p/3, an action at n fixes the output y mod q; allow all three lifts y,y+q,y+2q. For target rate C/D write T(V)(n)=min_a[Da−C+max_j V(y+jq)]. The upper proofs iterate max(0,T(V)) from zero to a fixed point; each state then has an action satisfying the upper inequality for every next digit.

For the dual at nine digits use C=38,D=17 and stop after 500 updates with actions a<=24. The potential W takes values 55 through 255 on units. The update is monotone in the iteration number and all entries are positive, so T(W)>=W without any clipping. For a>=25 the weight Da−C is already at least 387, greater than the entire oscillation 200 of W, which proves the same inequality with those actions. Therefore against **each** legal action some next digit gives Da−C+W(next)>=W(n). It follows that the adversary can force total cost at least (38h−200)/17 for any horizon h.

This adversary can be realized by an actual positive starting unit for a finite horizon against any deterministic policy that sees only these residues and its past observations. After j inversions the exact output is affine in the initial value, with coefficient 2^b/3^j. Once the first r+j starting digits are fixed, changing the next digit varies the next reported full state over exactly three lifts. Thus the adversary can construct a consistent starting residue modulo 3^(r+h), and choose an arbitrarily large positive representative. The construction selects a potentially different starting integer for each horizon and policy, and does not bind a path chosen with full knowledge of the original integer.

Using the existing [stable-shadow budget reduction](https://github.com/eliottcassidy2000/math/blob/04f8a28113b46040405e08baa3d7988814287065/research/collatz-first-spill-exact-conditioned-ternary-reserve-budget.md), substituting the eleven-digit upper bound lowers the coefficient of k in the eventual odd-count upper bound on an infinite progression to 2+(7/5)/log2(3/2). It does not settle the exact growth of the marked -2 preimage height.

## Replay

```js
function run(r,num,den,cap,W){const p=3**r,q=p/3,P=[1];for(let i=1;i<=W;i++)P.push(2*P.at(-1)%p);const S=Int32Array.from(Array.from({length:p},(_,i)=>i).filter(i=>i%3));const Y=new Int32Array(S.length*W),A=new Int8Array(Y.length),N=new Int8Array(S.length);for(let j=0;j<S.length;j++){let n=S[j],c=0;for(let a=n%3===1?1:2;a<=W;a+=2){let y=((P[a]*n+1)%p)/3;if(y%3){Y[j*W+c]=y;A[j*W+c]=a;c++}}N[j]=c}let V=new Int32Array(p),U=new Int32Array(p),max=0,min=0,inc=0;for(let k=1;k<=cap;k++){let ch=0;max=0;min=1e9;inc=1e9;for(let j=0;j<S.length;j++){let z=1e9;const end=j*W+N[j];for(let i=j*W;i<end;i++){let y=Y[i],v=den*A[i]-num+Math.max(V[y],V[y+q],V[y+2*q]);if(v<z)z=v}z=Math.max(0,z);const n=S[j];U[n]=z;if(z!==V[n])ch++;inc=Math.min(inc,z-V[n]);if(z>max)max=z;if(z<min)min=z} [V,U]=[U,V];if(!ch)return {r,num,den,W,k,max,min,root:V[2]};}return {r,num,den,W,cap,max,min,inc,root:V[2]}}
const expected=[
 [[10,20,9,500,20],{k:128,max:78,min:0,root:55}],
 [[11,11,5,900,16],{k:176,max:44,min:0,root:30}],
 [[9,38,17,500,24],{cap:500,max:255,min:55,inc:0,root:212}]
];
for(const [args,want] of expected){
  const got=run(...args);
  for(const [k,v] of Object.entries(want)) if(got[k]!==v) throw Error(JSON.stringify(got));
  console.log(got);
}
```
