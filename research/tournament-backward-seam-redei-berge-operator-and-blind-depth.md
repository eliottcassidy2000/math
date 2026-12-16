# The backward-seam operator on Rédei–Berge functions

**Proved.** Let W(T) add two vertices a,b with a→T→b and the backward arc b→a. The [donor classification](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e7e59f37fd99f03b6cdaa4d97fd13ca7b32d1203/sources/bombieri-lang-binary-donor-modular-backward-seam-classification.md) selects exactly this seam in its two quadratic exceptional lanes. The [Hamiltonian two-cover rule](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b2fedc9f51316997e5a054857a31e2b1edee1766/sources/bombieri-lang-backward-seam-hamiltonian-two-cover.md) lifts to an operator on the entire cycle-sensitive symmetric function, not just its path count.

Write U_T for the [Grinberg–Stanley Rédei–Berge function](https://arxiv.org/abs/2307.05569) in power sums p_j. In evaluation at P+t, replace p_j by p_j+t^j. Then
```
U_W(T)(P) = p_1² U_T(P) + 2 Σ_(j odd≥1) p_(j+2) [t^j] U_T(P+t).
```
In the tournament expansion of Grinberg–Stanley, each directed odd cycle of length at least three carries weight 2 and a power sum of its length; singletons have weight 1. A cycle touching either new endpoint must use both and the backward arc. Its remaining j vertices form one Hamilton path, and its length j+2 must be odd. The other cycles lie in the complementary induced tournament. If no cycle touches an endpoint both endpoints contribute p_1. Finally U_T(P+t) splits its cycle assembly between two alphabets; the t^j coefficient assigns exactly j vertices to the one-variable alphabet, where every power-sum factor is a power of t and the resulting coefficient counts Hamilton paths. This proves the operator, not a claim about transfer of the Lean proof. Its leading p_1 multiplication already shows why marking endpoint addresses is different from counting their traces.

## Scalar shadow and a Chan–Pak obstruction

Let C_T(k) count covers by k named directed paths, allowing empty colors. This is U_T with every power sum set to k. Its recurrence is
```
C_W(T)(k) = k² C_T(k) + k ( C_T(k+1) − C_T(k−1) ).
```
Indeed the difference of the two alphabet substitutions selects odd powers of t, and k colors plus one distinguished color have p_j=k+1. Alternatively, allocate a,b to different colors (k(k−1) choices), to the same color without the backward arc (requiring that color nonempty in T), or to the same color with the arc (splitting that color into two). For nonempty T this specializes to the two-cover formula at k=1. Starting from no vertices, the first path counts are 1, 1, 5, 37, 389, 5557, 103157.

Every monomial of C_T has degree congruent to |T| modulo two because a permutation of |T| vertices into odd cycles has that parity of cycle count. Consequently, for nonempty T,
```
H(W(T)) = C_T(1)+C_T(2) ≡ (1+(-1)^|T|) H(T) (mod 3).
```
**Every odd-order backward-seam board has path count divisible by three.** At even order a seam preserves whether three divides the count. In particular the nested even chain from the empty board never has a multiple of three, and a nested odd chain cannot reach any prime above three. This is a restriction on the marked seam carrier, not on the full Chan–Pak spectrum.

## The whole symmetric function cannot recover seam depth

Let X and Y start as the transitive order 0<1<2<3<4. For X reverse only (0,4); for Y reverse (0,4) and (0,2). Both score multisets are (1,1,2,3,3). Both have three directed triangles and one directed five-cycle. For Y the triangles are 012,014,034, and the only directed five-cycle is 0→1→2→3→4→0. Hence
```
U_X = U_Y = p_1^5 + 6 p_3 p_1² + 2 p_5.
```
X has the seam 4→0; Y has none, since no vertex of outdegree one points to a vertex of outdegree three. This is the first possible order of such a collision: at order three the seam is the cycle; at order four the seam is the unique strong type, with H=5 versus 3 for either cycle-plus-endpoint type and 1 for the transitive type.

The operator propagates this collision to every order 5+2r. At these orders seam endpoints, when present, are unique: a possible seam tail has exactly one outgoing arc, and if it lies in the known interior, that outgoing arc is already to the old tail, which does not have outdegree n−2. The two wrapped chains therefore have respective maximal peeling depths r+1 and r, despite equal full symmetric functions and equal score multisets. This is a concrete failure of replacing the [rooted size-change fiber](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/rooted-size-change) by even a cycle-sensitive global register.

## Independent path-cover replay

The recursion below counts unordered nonempty paths by anchoring the first block at the least unused vertex, then injects the blocks into k named colors. It checks 589 seam/parameter combinations and the five-vertex collision without using the odd-cycle expansion.

```js
function board(n,flips=[]){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i<j?!flips.includes(i+","+j):i>j&&flips.includes(j+","+i)));}
function wrap(A){const n=A.length;return board(n+2,["0,"+(n+1)]).map((R,i)=>R.map((v,j)=>i&&j&&i<=n&&j<=n?A[i-1][j-1]:v));}
function coeff(A){
 const n=A.length,N=1<<n,H=Array.from({length:N},()=>Array(n).fill(0)),S=Array(N).fill(0),B=Array.from({length:N},()=>Array(n+1).fill(0));
 B[0][0]=1;
 for(let x=1;x<N;x++){
  for(let i=0;i<n;i++)if(x>>i&1){
   const y=x^(1<<i);let z=y?0:1;
   for(let j=0;j<n;j++)if((y>>j&1)&&A[j][i])z+=H[y][j];
   H[x][i]=z;S[x]+=z;
  }
  const u=x&-x,y=x^u;
  for(let q=y;;q=(q-1)&y){
   for(let k=1;k<=n;k++)B[x][k]+=S[q|u]*B[x^(q|u)][k-1];
   if(!q)break;
  }
 }return B[N-1];
}
function ev(c,k){let b=1,z=c[0];for(let j=1;j<=k&&j<c.length;j++){b=b*(k-j+1);z+=b*c[j];}return z;}
let cases=0;
for(let n=0;n<=4;n++){
 const F=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)F.push(i+","+j);
 for(let m=0;m<1<<F.length;m++){
  const A=board(n,F.filter((_,i)=>m>>i&1)),u=coeff(A),w=coeff(wrap(A));
  for(let k=1;k<=n+4;k++){
   if(ev(w,k)!==k*k*ev(u,k)+k*(ev(u,k+1)-ev(u,k-1)))throw Error([n,m,k]);cases++;
  }
 }
}
const X=board(5,["0,4"]),Y=board(5,["0,2","0,4"]);
if(coeff(X).join()!=="0,9,33,31,10,1"||String(coeff(X))!==String(coeff(Y)))throw Error("collision");

if(cases!==589)throw Error(cases);
```
