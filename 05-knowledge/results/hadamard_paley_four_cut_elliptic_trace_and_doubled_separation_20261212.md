# The centered four-cut deck separates Paley from doubled tournaments

For a doubly regular tournament of order n with skew sign matrix S, let F(Q) count six-cycles after switching Q. For a quartet Q, let c(Q) be its number of cyclic triples, and T(Q)=sum_x product_(i in Q) S[x,i]. The centered unlabeled four-cut deck of F is the centered histogram of
```
V(Q) = (2n-22)c(Q) - 3T(Q).
```
This separates the Paley construction from literal double tournaments whenever both exist at the same order n≥11. At 31 and 47, explicit instances also have identical four-cut variances. The first two moments and all centered switch decks below size four miss the distinction.

## The arithmetic correction

The [quartet wedge formula](https://github.com/eliottcassidy2000/math/commit/0e9ac7317adfa5f530f699c9f8016ec2c133c372) gives quartic coefficient 3−4(c(Q)−1)−3T(Q) in cut bits. The degree-two Walsh coefficients are uniform by the [three-cut slice calculation](https://github.com/eliottcassidy2000/math/commit/4f57ef06b07599b6b55fcab38d5bb275d5f71173); sums of quartic coefficients through a vertex and through a pair are uniform by its harmonic decomposition. Thus the degree-zero, one and two terms in cut bits do not affect differences within a cut size. The difference in cubic coefficient between cyclic and transitive triples is exactly the observed three-cut difference 2(n−9). Summing the four cubic terms and the one quartic term inside Q proves the formula.

The mean of c is fixed since the tournament is regular, so its total number of cyclic triples is fixed and each is seen n−3 times. The sum of T over quartets in each row is the degree-four coefficient of (1+z)^((n−1)/2)(1−z)^((n−1)/2), namely binom((n−1)/2,2). Thus the centering is identical in V units for every doubly regular tournament of the order.

## The literal elliptic-curve link

For the Paley sign matrix over F_q (q≡3 mod 4), T(Q)=sum_x chi(product_(a in Q)(x−a)). The smooth completion y²=product_(a in Q)(x−a) is genus one, by its four distinct branch points in odd characteristic, with two rational points at infinity from the monic leading term. So it is an elliptic curve E_Q with exactly q+2+T(Q) points. The correction is therefore T(Q)=−1−a_q(E_Q), where a_q is Frobenius trace. [Hasse's bound, with proof in Sutherland's notes](https://math.mit.edu/classes/18.783/2022/LectureNotes7.pdf), gives T(Q)≤2 sqrt(q)−1. For q≥11, all Paley cards have V≥3−6 sqrt(q).

## Same coordinates in the doubled tournament

Use [Fermat's two-bank doubling](https://github.com/eliottcassidy2000/math/commit/08908df8ee0fe38496bb778755810869af1f4121) of a DRT R of order d, with cross-bank block I+R. Choose the four vertices A_i,A_j,B_i,B_j for any two distinct positions i,j. Every outside row has product +1: each position supplies equal signs in the A-bank or opposite signs in the B-bank, and the root supplies two of each. Directly the quartet has one cyclic triangle. Hence T(Q)=n−4 and V(Q)=−n−10 at doubled order n=2d+1. This is strictly below the Paley lower bound since n+13−6 sqrt(n)=(sqrt(n)−3)^2+4>0. The unlabeled reader detects a coherent four-vertex pairing after the labels are forgotten, without any general classification of tournaments.

At n=31, the double of the double of Paley 7 has raw V minimum −69 versus −21 for Paley 31. Their sums of V and V² agree, but the V³ sums differ by 145,096,704. This is also the difference in centered third-moment sums. For the two order-47 constructions the minima are −117 and −21. No Hamiltonian path spectrum or positivity over Spec Z is inferred.

## Replay

```js
function paley(n){const Q=new Set(Array.from({length:n-1},(_,i)=>(i+1)**2%n));return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:Q.has((j-i+n)%n)?1:-1));}
function double(R){const d=R.length,n=2*d+1;return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>{
 if(i===j)return 0;if(!i)return j<=d?1:-1;if(!j)return i<=d?-1:1;
 const a=(i-1)%d,b=(j-1)%d,c=(a,b)=>+(a===b)+R[a][b];
 return i<=d?(j<=d?R[a][b]:c(a,b)):(j<=d?-c(b,a):-R[a][b]);}));}
function hist(S){
 const n=S.length, M=new Map(),K=new Map(),
 tri=(a,b,c)=>+(S[a][b]===S[b][c]&&S[b][c]===S[c][a]);
 let v=0,sum=0,sum2=0,sum3=0,sum4=0;
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let d=c+1;d<n;d++){
  const C=tri(a,b,c)+tri(a,b,d)+tri(a,c,d)+tri(b,c,d);
  let T=0; for(let x=0;x<n;x++)T+=S[x][a]*S[x][b]*S[x][c]*S[x][d];
  const val=(2*n-22)*C-3*T;v++;sum+=val;sum2+=val**2;sum3+=val**3;sum4+=val**4;
  M.set(val,(M.get(val)||0)+1);const z=C+":"+T;K.set(z,(K.get(z)||0)+1);
 }
 return {count:v,sums:[sum,sum2,sum3,sum4],C:[...M].sort((a,b)=>a[0]-b[0]), CT:[...K].sort()};
}
for(const R of [paley(31),double(double(paley(7))),paley(47),double(double(paley(11)))])console.log(hist(R));
```
