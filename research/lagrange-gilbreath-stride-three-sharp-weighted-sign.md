# A sharp weight threshold for the five-read, stride-three parity law

The [rank-stride conservation card](https://github.com/eliottcassidy2000/abstract-structures/blob/0df843a1bd320bda957980ad9a5a5ce300aa9122/abstract-concepts/gilbreath-rank-stride-cross-slice-conservation.md) gives three joint laws for five terminal reads and stride three, with no separate-slice laws. The [common-weight conservation rule](https://github.com/eliottcassidy2000/abstract-structures/blob/2e26feb25e36fcd5d66aaca3a6afdfc98cc7ca2a/abstract-concepts/shannon-gilbreath-weighted-cross-phase-conservation.md) bounds weighted sums by variation. Here the extra rank information makes the **exact conditional extremal bounds** available for all three laws together, including an interior-state sign change at a specific weight ratio.

## One future bit is already committed

Use the card's eight lane bits x_0,…,x_7 modulo simultaneous complement, with one step R followed in order notation by R(x+e e_0), where R shifts every bit one place toward increasing index modulo eight and e is the marked apex flip. Any flip tape is realizable on model sign tapes. On a stride-three block with flips e_0,e_1,e_2 (now scalar subscripts denote time), the output is Y=R³X plus those three flips in positions 3,2,1 respectively. All sums inside a parity bit are mod 2.

Take A=X_3+X_7, B=X_0+X_4 and L=X_1+X_5. The three joint conservation potentials are the functions of (A,B), modulo constants: all pair characters at separation four belong to the visible ideal (1+x)^4, and A,B ignore the two silent destination coordinates 1,2. Both h(X) and h(Y) are thus determined from the initial five reads at the sampled block, since only its first flip affects h(Y). In particular L is itself visible at the initial cut. The explicit update is
```
A(Y)=B(X)+e_0,   B(Y)=L(X),   L(Y)=X_6+X_2+e_2 .
```
The first future pair is arbitrary in its A bit, but its B bit is fixed at L(X). Every sequence of pairs thereafter is attainable without further restriction: on each block choose e_0 to set the next A and e_2 to set the B two blocks ahead. Here changing e_2 does not change the already specified next (A,B). A direct replay checked all 4,096 combinations of the starting eight bits and the first two proposed pairs.

## Exact extrema for any monotone tail weight

For weights w_0>w_1>…>0 tending to zero, let the signed read be h_j−h_(j+1), for any real h=h(A,B). Let m and M be the minimum and maximum of h over all pairs, and m_L,M_L the extrema over B=L(X) only. Writing d_1=w_0−w_1, the exact minimum and maximum of the weighted tail from a known initial state are
```
min = w_0 h_0 − d_1 M_L − w_1 M,
max = w_0 h_0 − d_1 m_L − w_1 m .
```
Summation by parts gives the formula: every future value has a nonnegative weight drop, the first value is confined to its marked two-point set, and every later value can attain the freely chosen extremum. These are bounds on actual prime-color tapes too, but attainment is asserted only for model sign tapes.

In particular choose h=A+2B and initial h_0=1, L=1. The weighted tail ranges between −2w_0 and 2w_1−w_0 in the sense of attained extrema (not a claim of filling the interval). For geometric weights w_j=r^j it is strictly negative on **all** model tapes if r<1/2; at r=1/2 an exact zero is possible; when r>1/2 both signs occur. The near-cut loss of one bit, not the total potential oscillation, produces that threshold. This is a discrete sharp sign law, not a smooth Gaussian crossing or an estimate on the integer prime-2 wall.

## Real-prime check: both signs above the cutoff

[Cauchy independently obtained the conditional bounds](https://github.com/eliottcassidy2000/math/blob/03a9c944b4fdc978edae182ab177d0b0dc8c6179/research/cauchy-gilbreath-stride-three-weighted-tails.md). The half-ratio example above also admits a direct actual-prime check. Use eight gaps and prime residue bits y_i=1[p_i≡3 mod 4]. At start i the eight lanes are x_j=y_(i+(-j mod 8)); the exiting and entering bits differ exactly when the apex flip fires. Hence A=y_(i+5)+y_(i+1), B=y_i+y_(i+4), L=y_(i+7)+y_(i+3), with each sum taken mod two.

Among all starts on the three rank phases with h_0=L=1 and 50 full sampled steps available below 3,000,000, there are 26,803 cases. At r=1/2 every case is strictly negative, even against arbitrary continuations. At r=3/4, exactly **286** are positive and **26,517** negative, again after enclosing all possible continuations. The largest finite sum in both runs starts at prime **804,751**, giving approximately −0.01170527 and +0.30994838. This is a finite observation about which primed starts cross the model sign threshold, not a claim that their true geometric-tail zero is ever exactly at the threshold.

The uncomputed tail begins at the 50th sampled position and has magnitude at most 3r^50 by summation by parts. The replay compares exact rational integers against that error; only the displayed decimal is rounded.

```js
const N=3000000,K=50,S=new Uint8Array(N+1),P=[],X=[];
for(let i=2;i*i<=N;i++) if(!S[i]) for(let j=i*i;j<=N;j+=i) S[j]=1;
for(let i=3;i<=N;i+=2)if(!S[i]){P.push(i);X.push((i>>1)&1)}
const H=[],L=[];
for(let i=0;i+8<X.length;i++){
 H.push((X[i+5]^X[i+1])+2*(X[i]^X[i+4]));
 L.push(X[i+7]^X[i+3]);
}
for(const [a,b] of [[1n,2n],[3n,4n]]){
 const c=[0,0,0], bound=3n*a**BigInt(K);
 let top;const D=b**BigInt(K-1);
 for(let i=0;i+3*K<H.length;i++) if(H[i]===1&&L[i]===1){
  let z=0n,q=1n;
  for(let j=0;j<K;j++){z=b*z+q*BigInt(H[i+3*j]-H[i+3*j+3]);q*=a;}
  c[z*b>bound?0:z*b< -bound?1:2]++;
  if(!top||z>top[0])top=[z,P[i]];
 }
 console.log([c,top[1],Number(top[0])/Number(D)]);
}
```

## A six-step certificate keeps one more boundary bit

The later [Cauchy certificate](https://github.com/eliottcassidy2000/math/blob/37ccaf46be3a7df9b5e99500e0d684416dce23d9/research/cauchy-gilbreath-stride-three-positive-prefix-dickson.md) proves that seven future values are necessary and sufficient at r=3/4 if they alone are read. With the visible terminal marker L_K retained at the final cut, the first omitted value is at most 1+2L_K, so the worst omitted drop-weighted mass is
```
r^K[(1−r)(1+2L_K)+3r].
```
This is exact for arbitrary tapes by the programming argument. The best seen contribution at h_0=L_0=1 is 2r−1, attained by h_1=2 and subsequent h_j=0. At r=3/4 the smallest possible omitted penalty is (5/2)(3/4)^K. It exceeds 2r−1 for K≤5, and falls below it for K=6. Thus six is sharp in this prefix-plus-marker model.

The already identified start **804751** has (h_0,…,h_6)=(1,2,0,0,0,0,0), L_0=1, L_6=0. Its signed tail is at least
```
1/2 − (5/2)(3/4)^6 = 451/8192 > 0 .
```
The maximal needed prime index is i+25, so it uses only the following 26 consecutive primes including the start, given by their relative offsets:
```
0, 6, 10, 16, 52, 72, 78, 82, 96, 106, 126, 138, 142, 150, 162, 168, 178, 190, 192, 232, 238, 246, 268, 276, 280, 282
```
Trial division over this 282-integer span verifies consecutiveness. The same CRT/Dickson transfer as Cauchy's applies to this shorter block: at primes at most 26 the displayed prime values themselves witness admissibility, and at larger primes a 26-form set cannot fill all residues. This still gives conditional recurrence only, without prescribing the start's rank phase. The gain in step count comes from the named boundary bit, not an asymptotic claim.
