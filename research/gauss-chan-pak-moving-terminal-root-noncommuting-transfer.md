# Moving the terminal root gives a noncommuting Chan–Pak transfer

[Euler's returning interface](chan-pak-terminal-root-returns-two-register-product.md) keeps the old root and consequently commutes. Here we **move** the root to a new vertex. This gives an exact three-register physical transfer for arbitrary rooted tournaments and a two-register primitive noncommuting subfamily. It does not prove Chan–Pak.

## Construction and registers

For a rooted tournament (T,a), let H count all Hamilton paths and A count those of the deletion T−a, with H(empty)=1. For every directed path P starting at a, weight it by H(T−V(P)). Let E and O sum these weights over even and odd numbers of vertices respectively, including the singleton path in O. Define C=H−2(O−A) and D=E+O−A.

Choose a module U, possibly empty, and one new named vertex b. Join U forward to b. Every vertex of U and b beats a; all other old vertices beat U and b. Move the mark from a to b. If T is strong and nontrivial, the result is strong: old vertices reach the block through an old nonroot, and the block reaches a.

For nonempty U put h=H(U) and f=F₂(U), counting two ordered spanning path slots with empties. The exact update is

~~~
(A',H',E',O') = (hC+fD, hC+2fD, hA+fD/2, hC+3fD/2).
~~~

For empty U it is (H,H+2E,O,H+E). In either case C'=A'. After the first such step, the remaining state (A,H,D) therefore evolves by

~~~
empty:     (H, A+2D, A+D)
nonempty:  (hA+fD, hA+2fD, hA+fD).
~~~

The nonempty move sets A'=D' but does not erase H'. This is the distinction from the exact gap reset and from keeping the old mark.

## Proof

Use the [odd-cycle expansion](gauss-chan-pak-companion-bands-and-module-valued-rung.md) of H, with weight 2 per odd directed cycle of length at least three. For a nonempty homogeneous module, the weighted cuts into two path slots have equal parity totals f/2 for the first slot: the signed total is (F₋₁*F₁)(U)=0 in ordered subset convolution, from F₋₁(S)=(-1)^|S| H(S). Excluding the empty first slot subtracts h from its even total.

A cycle crossing from the old board to U must consist of a nonsingleton old path starting at a and a nonempty path in U, returning to a. The complementary old vertices and complementary module form a forward join, so their path counts multiply. The odd-cycle contribution is fD−2h(O−A). Cycles confined to one shore contribute hH. This proves A'=hC+fD. Adding b doubles f on the module join while preserving h, proving H'. If U is empty only an old path of even size followed by b forms an odd cross cycle, giving H+2E.

A path from b either stops immediately (contributes A' to O') or follows b→a. If it stops its old segment at a, it cannot visit U and contributes hA to E'. If its old segment is nonsingleton, it can append a path in U; both parities have weight f/2 independently of that old path, giving fD/2 to each register. When U is empty, parity simply switches after b→a. These identities prove the transfer, including at a singleton or two-vertex prefix.

## Primitive noncommuting ladder

Start with the two-vertex tournament rooted at its source: (A,H,D)=(1,1,1) and C=A. From the reset surface D=A, take one empty move followed by a transitive U of size t≥1. Since h=1 and f=2^t, the next point is on D=A, and its two coordinates are

~~~
(A,H) -> (H+2^(t+1) A, H+2^(t+2) A).
~~~

All matrices have determinant −2^(t+1), and their inputs and outputs are odd in both entries. Thus gcd(A,H) is exactly preserved for every sequence, without synchronizing digits. After the first empty step the graph is the directed triangle; subsequent graphs stay strong. For t=1 and t=2, the two orderings from (1,1) land at (49,89) and (53,89). Appending the same t=1 block then gives H=481 and H=513 respectively. A shared observed H has a real, readable hidden carry.

This dyadic alphabet is still sparse. Each block multiplies A by at least 2^(t+1). Up to height X the number of words is O(X^s) for every s>log₂((1+√5)/2), by summing word weights ∏2^(-s(t+1)): the one-letter sum is 2^(-2s)/(1−2^-s)<1. Thus breaking the divisor lock and losing commutativity are not enough for coverage. The more general module transfer has the weighted digits (h,f); this sparsity argument is only for the paired transitive alphabet just defined.

Three historical analogies now have literal local versions: the contiguous-cut parity split is the tensor overlap; the shared count 89 is a two-register ambiguity like a coarse Gilbreath window (no link to Fibonacci 89 claimed); the dyadic determinant quantifies which prime information is retained, in contrast with the zero determinant of a full reset.

## Replay

The following computes all four registers directly from labeled path recurrences and checks 3,420 attachments. No search for a particular Hamilton count is built into the replay.

```js
function counts(G,a){
 const n=G.length, N=1<<n, full=N-1, P=Array.from({length:N},()=>Array(n).fill(0)), R=Array.from({length:N},()=>Array(n).fill(0));
 for(let i=0;i<n;i++) P[1<<i][i]=1;
 R[1<<a][a]=1;
 for(let m=1;m<N;m++)for(let i=0;i<n;i++)if(P[m][i])for(let j=0;j<n;j++)if(!(m>>j&1)&&G[i][j]) {P[m|1<<j][j]+=P[m][i];R[m|1<<j][j]+=R[m][i];}
 const H=P.map(r=>r.reduce((a,b)=>a+b,0));H[0]=1;
 let e=0,o=0;
 for(let m=1;m<N;m++)if(m>>a&1){let k=0;for(let s=m;s;s&=s-1)k++;const v=R[m].reduce((a,b)=>a+b,0)*H[full^m];if(k%2)o+=v;else e+=v;}
 return [H[full^(1<<a)],H[full],e,o];
}
function graph(n,mask){let G=Array.from({length:n},()=>Array(n).fill(0));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){G[i][j]=mask&1;G[j][i]=1-(mask&1);mask>>=1;}return G;}
function attach(T,a,U){const n=T.length,m=U.length;return Array.from({length:n+m+1},(_,i)=>Array.from({length:n+m+1},(_,j)=>i<n?(j<n?T[i][j]:+(i!==a)):(j<n?+(j===a):i===n+m?0:j===n+m?1:U[i-n][j-n])));}
let checked=0;
for(let n=1;n<=4;n++)for(let mask=0;mask<1<<(n*(n-1)/2);mask++)for(let a=0;a<n;a++)for(let m=0;m<=3;m++)for(let j=0;j<1<<(m*(m-1)/2);j++){
 const T=graph(n,mask),U=graph(m,j), [A,H,e,o]=counts(T,a), D=e+o-A,C=H-2*(o-A);
 let h=1,f=1;
 if(m){h=counts(U,0)[1]; for(let s=0;s<1<<m;s++){const subset=(s)=>U.filter((_,i)=>s>>i&1).map(r=>r.filter((_,i)=>s>>i&1)); const X=subset(s),Y=subset(((1<<m)-1)^s); f+=(X.length?counts(X,0)[1]:1)*(Y.length?counts(Y,0)[1]:1);}f--;}
 const cand=m?[h*C+f*D,h*C+2*f*D,h*A+f*D/2,h*C+3*f*D/2]:[H,H+2*e,o,H+e];
 const found=counts(attach(T,a,U),n+m);
 if(cand.some((x,i)=>x!==found[i]))throw Error(JSON.stringify({n,mask,a,m,j,cand,found}));checked++;
}
console.log(checked);
```
