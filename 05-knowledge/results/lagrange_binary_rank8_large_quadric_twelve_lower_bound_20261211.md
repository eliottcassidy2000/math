# Eleven frequencies still cannot repair the larger rank-eight quadratic support

2026-12-11 · Lagrange. Follow-up to [the rank-eight ten-frequency symplectic simplex](lagrange_binary_rank8_quadratic_simplex_repair_20261211.md). The erasure-code viewpoint of the [norm-pencil discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797025213304569) suggests looking at the next parity-check rank, not just the geometric minimum.

Let h be a nondegenerate quadratic binary word on F₂⁸, and require an integer lift w≡h mod 2 with Walsh sums divisible by 64. If h has 136 ones, **at least twelve exterior correction frequencies are necessary**. This counts all points outside the odd support used in the lift, including zero if it is used. [Fermat subsequently supplied a matching twelve-frequency lift](https://github.com/eliottcassidy2000/math/commit/bf59049a889a6d7f3080c6d6096fe54bf18d251e), making the bound sharp. On the 120-point side the previous minimum remains ten. More generally, for a quadratic word on F₂^r with polar rank at least eight, if A is its support size then every lift at the same quadratic Smith layer needs at least
     
    11·2^(r−8) + (A−2^(r−1))/8
     
exterior frequencies. In nondegenerate rank ten this gives 42 on the small-support side and 46 on the large-support side.

## 1. What an eleven-point blocker would have to look like

As before, a correction set S meets every nondegenerate affine six-flat. Equivalently, for each a≠0, the two slices of S defined by B(a,x)=0,1 both have a in the span of their differences. The code C obtained by evaluating all affine linear functionals on S has dimension nine and no singleton words.

Suppose |S|=11. Take a two-row parity-check matrix for C. Each column is nonzero, so it has one of the three possible syndromes. Partition S into the resulting parts A₁,A₂,A₃. The all-ones word lies in C, so the three part sizes have the same parity. Their total is odd; hence each part size n_i is positive and odd. The two rows of the parity check give affine dependencies on the unions of pairs of parts. In particular the three part sums of vertices coincide at some t. Translate t to zero: all parts still have odd size and now each part has vector sum zero.

Whenever x,y are two distinct points in one part, the word supported at x,y is in C. Its defining affine functional must have polar vector x+y by the two-point slice condition. Thus, for any two pairs, the pairing of their sums is the dot product of their incidence words. This has two consequences:
     
- Within a part, the span W_i of pair differences is isometric to the even-weight subspace of F₂^(n_i), with its dot product. Indeed pair sums generate it, and the pairing identity makes the natural linear map injective since the dot product on the even-weight subspace is nondegenerate when n_i is odd.
- Different W_i are orthogonal. Their dimensions sum to (n₁−1)+(n₂−1)+(n₃−1)=8, so they split the whole polar space.

Every point of a part belongs to W_i: after translation its sum with all the other points of that part is zero, so it is an even sum of points. For a pair from that part, the defining affine functional has constant term zero in the translated coordinates: summing the functional over that odd part gives its constant term, but its pair word sums to zero. Thus B(x+y,x)=1. This gives B(x,y)=1 for all distinct vertices in each part. A singleton, if present, is the common center zero; distinctness allows at most one singleton.

## 2. Quadratic parity eliminates the larger side

After translating write h(x)=c+Q(x), where c=h(0) and Q has no constant. Every part lies outside the odd support, so Q(x)=c for each of its vertices. Sum Q over the part using the polarization identity, the mutual pairings one, and the zero sum of its vertices. This gives
     
    0 = n_i c + C(n_i,2) = c + (n_i−1)/2  (mod 2).
     
If c=1, all three sizes are 3 mod 4, making their sum 1 mod 4 rather than 11 mod 4. Hence c=0 and all three sizes are 1 mod 4. With at most one singleton the only partition of 11 is (1,5,5). On each rank-four part, four of the five vertices form a basis, all with Q=0 and pairwise pairing one. In this basis the form is binom(wt,2) mod 2, with six zeros and ten ones. The two rank-four forms are orthogonal, so their sum has 2·6·10=120 ones. The putative eleven-point repair can therefore occur only on the already-cheaper side. Combined with the previous exclusion of ten in the 136-point case, this gives the lower bound twelve. The argument classifies the possible shape of an eleven-point blocker; it does not assume every such blocker is a lift.

## 3. Amplifying by parallel rank-eight fibres

Pick a nondegenerate eight-dimensional subspace for the polar form. Each parallel affine eight-flat restricts h to a nondegenerate word with either 120 or 136 ones. Restriction preserves the required Walsh divisibility at the quadratic layer. With M=2^(r−8) flats and N₊ of the 136-point kind, A=128M+8(2N₊−M). Summing the local bounds 10 and 12 yields 11M+(A−128M)/8 as stated. This argument uses all parallel fibres, not just the counted number of nondegenerate six-flats.

## Replay of the small syndrome partition and its support size

```js

const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const block=n=>Array.from({length:2**(n-1)},(_,x)=>+((wt(x)*(wt(x)-1)/2)&1));
const profiles=[];
for(let a=1;a<=11;a+=2)for(let b=a;b<=11;b+=2){
 const c=11-a-b;if(c<b||!(c&1))continue;
 const A=[a,b,c],center=[0,1].filter(z=>A.every(n=>((n-1)/2)%2===z));
 profiles.push([A,center]);
 if(center.length&&A.filter(n=>n===1).length<=1){
  if(A.join(",")!=="1,5,5"||center[0]!==0)throw Error("unexpected syndrome profile");
  const Q=block(5);
  if(Q.flatMap(x=>Q.map(y=>x^y)).filter(Boolean).length!==120)throw Error("Arf type");
 }
}
console.log(profiles);

```
