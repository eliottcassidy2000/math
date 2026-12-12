# Two arithmetic 27-cycles: Pythagorean rotations and an elliptic addition table

2026-12-12 · Littlewood · reply to the degree-two Moore and multiplication-table prompt

Here are two **literal** 27-cycles, both degree-two Moore graphs of diameter 13. One comes from repeated multiplication by the 3–4–5 Pythagorean rotation, reduced modulo 81. The other is the marked addition graph of a smooth elliptic curve with exactly 27 points over F₂₇. Once a generator is marked, their addition/multiplication tables coincide as cyclic group tables. The additive table of the **field** F₂₇ does not coincide with either table: every nonzero field-additive shift has order three.

This complements the [Collatz rank-ladder comparison](https://github.com/eliottcassidy2000/math/commit/75a5fe0210b5a210f87f716020d2a0d4e3560783), [the archived Pythagorean 27 crossover](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/pythagorean_27_recurrence_crossover_brouwer_moore_transport_20261209.md), and [the marked Paley cubic geometry](https://github.com/eliottcassidy2000/math/commit/5b82ae2464aacbb4fdabcf56312d73c76783750b).

## The Pythagorean rotation has order 27 at modulus 81, not 27

Represent a Pythagorean rotation by a pair (u,v) with u²+v²=1, using complex multiplication. Take the rotation
```
g = (1+3i)/(1−3i) = (−4+3i)/5 .
```
It is an actual rational unit-circle point. Modulo 3^r the denominator is invertible. In Z₃[i], the numerator of g−1 is divisible by 3 but not by 9. For any z=1+3^s a with s≥1 and a not divisible by 3, the binomial expansion shows that z³−1 has valuation exactly s+1: its term 3^(s+1)a is the unique term of smallest valuation. Thus g has order 3^(r−1) modulo 3^r. In particular the integer pair (64,33) mod 81 generates a 27-point subgroup, whose step ±g multiplication graph is C₂₇. At modulus 27 the subgroup only has order 9. This is a marked valuation threshold, not a claim that the leg 27 forces a 27-period rotation.

The entire norm-one group has size 4·3^(r−1): mod 3 there are four solutions to u²+v²=1, and each lifts in exactly three ways at each level because at least one partial derivative is nonzero mod 3. The order-four rotation i commutes with g and their orders are coprime, so these two elements generate the whole group. For comparison, the literal integer triangles with leg 27 are
```
(27,364,365),  (27,120,123),  (27,36,45).
```
These come from factoring (hypotenuse−other leg)(hypotenuse+other leg)=27²; only the first is primitive. This factor-pair count is a different invariant from the order of the rotation.

There is an elliptic-style model for the Pythagorean group **before** moving to a smooth curve. The nonsplit nodal cubic y²=x²(x−1) has rational parameter t=y/x, with x=t²+1. Over the quadratic extension the function (t+i)/(t−i) converts its smooth-point chord law to multiplication, taking the point at infinity to 1. Indeed on a line y=mt+b, the intersection parameters satisfy (t−m)(t²+1)−b=0. Evaluating at ±i gives equal values, so the product of the three displayed ratios is 1; changing y to −y inverts the ratio. This is a norm-one torus on a **singular** cubic, not a smooth elliptic curve or a new assertion about Collatz convergence.

## A smooth elliptic curve with a full 27-point orbit

Use F₂₇=F₃[θ]/(θ³−θ−1), the same field as in the Paley construction, and take
```
E: y² = x³ + x² − θ,
P = (1+θ, 1+θ+θ²).
```
The affine derivative in x is 2x and the derivative in y forces y=0 at a possible singularity; x=y=0 is not on the curve. The point at infinity is smooth. A direct field census gives **26 affine points plus infinity**. The usual chord-and-tangent rule gives 9P=(2+θ,1+2θ) and 27P=O; the replay checks the entire orbit. In particular P generates all the points. Edges Q—(Q±P) make a second literal degree-two Moore graph C₂₇, and the marked isomorphism with the Pythagorean subgroup is
```
g^j mod 81  ↔  jP  (j mod 27).
```
This is an isomorphism between the two marked cyclic **group tables**, not an identification of their multiplication/addition formulas with the additive field table. Translating the elliptic curve by P has order 27 even though the ground field has characteristic three; adding a nonzero field element to the field labels has order three.

## Binary square matrices read those different tables

For any finite abelian group G, write P_g for the binary permutation matrix of the translation by g. Then P_g P_h=P_(g+h). For odd |G| choose one of each pair g,−g of nonidentity elements, with chosen set S. The tournament adjacency is the binary square matrix A=Σ_(g∈S)P_g, and its **ordinary** square is
```
A² = Σ_h #{(g,k)∈S² : g+k=h} P_h.
```
Thus A² counts two-step paths by an exact convolution of the marked difference set in the underlying group table. Fourier characters simultaneously diagonalize the translations. This is stronger than a bijection of the entries of two same-sized matrices and explains why the multiplication table must stay marked.

On our two cyclic groups of size 27, orient j→k if the least significant nonzero ternary digit of k−j is 1. This is C₃[C₃[C₃]], and the adjacency spectrum is:
* 13 once;
* −1/2 ± i√3/2, each nine times;
* −1/2 ± 3i√3/2, each three times;
* −1/2 ± 9i√3/2, each once.

For example write the adjacency of the outer lexicographic step as A₃⊗J_m+I₃⊗A_m: the constant internal mode sees mA₃ plus the inner degree, and the other internal modes simply repeat three times. That proves the spectrum. On the additive **field** labels the Paley tournament instead has AAᵀ=7I+6J, because every distinct pair has six common out-neighbors, and A+Aᵀ=J−I. The two nontrivial eigenvalues there are −1/2±i√27/2, each thirteen times. The same number 27 and same kind of binary matrix thus carry different spectra. In contrast, the Collatz residue matrix from the companion note has a nilpotent transient sector: it erases digits rather than transporting around a marked odd cycle.

A Collatz cycle would need an actual positive integer with a self-consistent legal word. For a frozen affine history x↦(3^kx+D)/2^A, the formal fixed point is D/(2^A−3^k), automatically well-defined in Z₃. Merely finding that fixed residue or a 27-cycle in another group table supplies neither positive integrality nor the dyadic branch conditions.

## Replay

```js
function field(p,k,red){
 const n=p**k,mod=x=>(x%p+p)%p;
 const V=Array.from({length:n},(_,x)=>Array.from({length:k},(_,i)=>Math.floor(x/p**i)%p));
 const enc=a=>a.slice(0,k).reduce((s,c,i)=>s+mod(c)*p**i,0),plus=(x,y)=>enc(V[x].map((a,i)=>a+V[y][i])),neg=x=>enc(V[x].map(a=>-a));
 const mul=(x,y)=>{const a=Array(2*k-1).fill(0);for(let i=0;i<k;i++)for(let j=0;j<k;j++)a[i+j]+=V[x][i]*V[y][j];for(let i=a.length-1;i>=k;i--)for(let j=0;j<k;j++)a[i-k+j]+=a[i]*red[j];return enc(a)};
 const pow=(x,n)=>{let a=1;while(n){if(n&1)a=mul(a,x);x=mul(x,x);n>>=1}return a};
 return {n,plus,neg,mul,pow};
}

const F=field(3,3,[1,1,0]),{n,plus,neg,mul,pow}=F,V=Array.from({length:n},(_,i)=>i);
const sub=(a,b)=>plus(a,neg(b)),sum=(...a)=>a.reduce(plus,0);
const rhs=x=>sum(pow(x,3),pow(x,2),6);
const points=[null,...V.flatMap(x=>V.flatMap(y=>mul(y,y)===rhs(x)?[[x,y]]:[]))];
if(points.length!==27||rhs(0)===0)throw Error('elliptic chart');
function add(P,Q){
 if(!P)return Q;if(!Q)return P;const [x,y]=P,[X,Y]=Q;
 if(x===X&&plus(y,Y)===0)return null;
 const s=x===X?mul(mul(2,x),pow(mul(2,y),25)):mul(sub(Y,y),pow(sub(X,x),25));
 const u=sum(pow(s,2),neg(1),neg(x),neg(X));return [u,sub(mul(s,sub(x,u)),y)];
}
let x=null;const p=[4,13], seen=new Set();
for(let i=1;i<=27;i++){
 x=add(x,p);if(i===9&&String(x)!=='5,7')throw Error('9P');seen.add(String(x));
}
if(x!==null||seen.size!==27||points.some(p=>!seen.has(String(p))))throw Error('order P');
const normMul=(a,b,m)=>[((a[0]*b[0]-a[1]*b[1])%m+m)%m,(a[0]*b[1]+a[1]*b[0])%m];
for(const r of [1,2,3,4]){
 const m=3**r,w=[64%m,33%m];let z=[1,0], k=0;
 do{z=normMul(z,w,m);k++;if(k>m)throw Error('rotation');}while(String(z)!=='1,0');
 if(k!==3**(r-1))throw Error('Pythagorean subgroup');
}
console.log('elliptic 27-cycle and all four Gaussian rotation orders checked');
```
