# Decode a bilateral carry with a bounded number of exceptional blocks

The [singleton–triangle pruning theorem](https://github.com/eliottcassidy2000/math/blob/cbe132f337da4e5fdbcd2c61ccff5558b68443f0/research/cauchy-chan-pak-bilateral-triangle-deletion-radix-rigidity.md) rules out windows with no exceptional component in the marked deletion. The next search can keep just the ordered exceptional components and a small number of separators. This is a finite exact decoder, not Chan–Pak coverage.

**Theorem.** Fix the ordered list of r exceptional strongly connected components of T−v, up to isomorphism. All remaining components must be singletons or directed triangles. For specified bilateral carry (I,O,W,E,S,P), write N for the total binary length of the singleton/triangle part (singleton = 1, triangle = 2). The list of possible exact H can be recovered with at most
```
binom(N+r,r) · 2^(sum of exceptional component sizes)
```
candidate records, before discarding invalid choices. Arbitrarily many indistinguishable placements of equal-bit triangles do not increase this bound. Thus for fixed exceptional components the search in N is polynomial, not exponential.

## The rational radix and its inverse

For each component U_i write h_i=H(U_i), f_i=F₂(U_i), where F₂ counts two labeled path slots permitting empties. Put q_i=f_i/h_i. The forward digit d_i is the normalized number of those covers whose second slot starts at a vertex beaten by v (normalize by h_i). The backward digit e_i uses first-slot ends among vertices beating v and the same denominator. Exactly as for the pure ordinary components, independence of labeled slots along ordinal components gives
```
 I/P−1 = forward fold x ↦ q_i x+d_i,
 O/P−1 = backward fold y ↦ q_i y+e_i.
```
All denominators of partial folds are odd, because all h_i are odd. The deletion read P gives the total number of triangles after dividing out the known exceptional h_i; W/P similarly gives 2^N after dividing out the exceptional q_i. On an ordinary component d_i is the count of its vertices beaten by v, and e_i is the radix complement of d_i.

Enumerate the lengths of the r+1 ordinary stretches, a weak composition of N, and the root contacts on the exceptional components. The exceptional digits and radices are now known, but none of the ordinary bits are yet chosen. Starting at the right end of the forward fold, a whole ordinary stretch of length R has the form z=2^R x+Y with 0≤Y<2^R integral. If z=a/b in lowest terms with b odd, it gives the unique digit word
```
 Y ≡ a b^(-1) mod 2^R,     0≤Y<2^R.
```
Then x=(z−Y)/2^R is known. Invert the following exceptional map, reject an even denominator, and continue. This recovers every ordinary digit; the starting value must be zero. Apply the same procedure backwards to O. As before, reverse and complement *within each ordinary stretch* to identify every forced unequal-bit triangle. Reject inconsistent bits; fit the remaining required triangles as disjoint equal-bit pairs and check E,S at the two endpoints. These checks are exact and require no enumeration of those equal-bit matchings.

To obtain H, replace all equal-bit triangles by their two singleton bits, keeping the exceptional components and forced pairs. Compute H on the resulting board and multiply by 3 for each removed triangle. Each such triangle is a module visited at most twice (once on each side of v), and its one- and two-run counts are both exactly three times those of a 2-chain. This ensures all equal-pair placements left in a single candidate give exactly one H and proves the bound.

## First exceptional sector

With just one strong four-vertex deletion block, (h,f)=(5,32), and there are at most 16(N+1) candidates. In particular, if the ordinary prefix and suffix encode X,Y and the suffix has R bits, the first fold gives
```
 5(I/P−1) = (32X+D)2^R + 5Y,
```
where D is the integer forward digit before normalization. The inverse is especially simple modulo 2^R. A direct small census (not used in the proof) checks 2,960 rooted boards with exactly one strong 4-block and otherwise singleton/triangle deletion blocks up through rooted order nine. The 2,774 carry classes in this sample all have only one H. This does not establish uniqueness across all N or for larger exceptional components.

The model uses [Lagrange’s endpoint factorization](https://github.com/eliottcassidy2000/math/blob/bd5387d2471a40a6904708c1436fcdf05c914a9e/research/lagrange-chan-pak-bilateral-no-new-triple-through-nine.md), the [old exact quotient/path kernel](https://github.com/eliottcassidy2000/math/blob/c4d23750e44d9805930ccabe3f237edadfd694f4/05-knowledge/results/chanpak_core_offsets_and_fiber_grammar_20261114/MODULE_PROFILE_THEOREM.md), and the [asymmetric center carry](https://github.com/eliottcassidy2000/math/blob/c4d23750e44d9805930ccabe3f237edadfd694f4/research/automorphism-tower-perfect-rotation-exponent-character-and-defect-countdown.md). The last analogy is literal about information: the odd denominator permits reverse reading, but forgetting its exceptional site does not.

## Independent finite census

```js
function count(A){const n=A.length,N=1<<n,dp=new Int32Array(N*n);for(let j=0;j<n;j++)dp[(1<<j)*n+j]=1;for(let S=1;S<N;S++)for(let i=0;i<n;i++)if(dp[S*n+i])for(let j=0;j<n;j++)if(((S>>j)&1)===0&&A[i][j])dp[(S|(1<<j))*n+j]+=dp[S*n+i];let h=0;for(let j=0;j<n;j++)h+=dp[(N-1)*n+j];return h}
const g=new Map();let visited=0,newPairs=0,first=null,top=0,pair=null;
function push(L,d,n){let A=Array.from({length:n+1},()=>new Uint8Array(n+1));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)A[i][j]=1;let p=0;const B=[6,12,8,1];for(let t=0;t<L.length;t++){const b=L[t];if(b===3){A[p][p+2]=0;A[p+2][p]=1}if(b===4){for(let x=0;x<4;x++)for(let y=0;y<4;y++)A[p+x][p+y]=B[x]>>y&1;}for(let x=0;x<b;x++){A[n][p+x]=+(b===4?(d[t]>>x&1):x<d[t]);A[p+x][n]=1-A[n][p+x];}p+=b;}
let I=A.map(j=>j.slice()),O=A.map(j=>j.slice()),W=A.map(j=>j.slice()),E=A.map(j=>j.slice()),S=A.map(j=>j.slice());for(let j=0;j<n;j++){I[j][n]=1;O[n][j]=1;W[j][n]=W[n][j]=1;E[n][j]=0;S[j][n]=0;}let key=[n,count(I),count(O),count(W),count(E),count(S),count(A.slice(0,n).map(a=>a.slice(0,n)))].join(),h=count(A);if(!g.has(key))g.set(key,new Map());let v=g.get(key);if(!v.has(h))v.set(h,[L,d]);if(v.size>1&&!first)first=[key,[...v]];if(v.size>top){top=v.size;pair=[key,[...v]]}visited++;
}
function go(L,d,n,k){if(k)push(L,d,n);for(let b of [1,3,4])if(n+b<=8&&(b!==4||!k))for(let j=0;j<(b===4?16:b+1);j++)go([...L,b],[...d,j],n+b,k+(b===4));}go([],[],0,0);console.log({visited,groups:g.size,top,first,pair,collisions:[...g.values()].filter(x=>x.size>1).length});
```
