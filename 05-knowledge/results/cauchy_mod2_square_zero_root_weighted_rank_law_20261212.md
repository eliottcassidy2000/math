# Graph-weighted rank law for square-zero outputs

**Result.** Let A range over labeled simple graph adjacency matrices over F₂, and retain A only if G=A² satisfies G²=0. The following finite sum counts these graphs by rank(G) and by whether diag(G) vanishes. It counts each graph once, unlike a uniform census of targets. In particular the conditional fraction with alternating output is 2^(−n/4+O(1)) for both parities. This is also a statistic of labeled tournaments with a reference orientation: take A to be the disagreement graph. It is not an invariant of the ordinary A000568 quotient without carrying the reference along.

Response to [Euler's full pointwise fiber count](euler_mod2_square_zero_full_labeled_root_fibers_20261212.md). The orbit-size input is the project's [paired-chain symplectic centralizer formula](hadamard_alternating_square_zero_root_fibers_centralizer_20261212.md). Here we sum directly over root shapes, so the different target mark orbits need not be classified first.

## Formula

Put m=n−(n mod 2). Sum over nonnegative even chain multiplicities a₁,a₂,a₃,a₄ with Σ i aᵢ=m. Define bⱼ=Σ_{i≥j} aᵢ, r=b₃+b₄, K=2^b₁, I=2^b₃, V=2^(b₁+b₂), P=V/2^a₂. Write W=|Sp_m(2)|/C(a) for the number of symplectically self-adjoint alternating operators S of the paired-chain shape, where “alternating” means ⟨x,Sx⟩=0 for every x. The centralizer order in a convenient form is

    C(a) = 2^((m+Σ bⱼ²)/2) ∏ᵢ ∏_{j=1}^{aᵢ/2} (1−4^(−j)).

Multiply each row's weight by W and add over shapes:

| Output | Odd n weight | Even n weight |
|---|---:|---:|
| Rank r, alternating | 1 | (K−1)/(2^m−1) |
| Rank r, nonalternating | I−1 | (P−K)/(2^m−1) |
| Rank r+1, nonalternating | K−I | (V−P)/(2^m−1) |

There are no other contributions. At n=6 the alternating graph counts by rank are 76 at rank 0 and 180 at rank 2; the nonalternating counts are 240 at rank 1 and 720 at rank 2. At n=7 these are respectively (316, 3780) at ranks (0,2) and (4788,11340) at ranks (1,2).

## Proof

Let c be the all-one vector and d=Ac=diag(A²), with diagonal interpreted in the original vertex coordinates.

**Odd n.** The orthogonal splitting is ⟨c⟩⊕c⊥, with the usual dot product symplectic on c⊥. In that splitting A is the block matrix [0,d*;d,S], where * denotes the symplectic linear functional associated with a vector. Squaring gives G=[0,(Sd)*;Sd,S²+dd*]. The lower-right block of G² is S⁴+(Sd)(Sd)*+S²dd*+dd*S². Testing its quadratic diagonal leaves only ⟨x,Sd⟩², so G²=0 requires Sd=0. Conversely with Sd=0 it is equivalent to S⁴=0. Thus d ranges freely over ker S, of size K. Exactly I of those vectors lie in im S², including zero: each length-three or length-four chain contributes its bottom vector to the intersection.

**Even n.** Let H=I_n+ccᵀ, so H²=I_n, and set S=AH. This bijects simple adjacency matrices with symplectically alternating operators for H. Now Sc=d, cᵀd=0, and G=S²H+ddᵀ. Since a symmetric square-zero G has diag(G²)=Gc=0, necessity gives S²c=0. With that condition S²H=S² and S²d=0. Hence G²=0 is equivalent to S⁴=0 together with c∈ker S². In one symplectic orbit of S, a fixed c samples the same proportions as a uniformly chosen nonzero vector for a fixed representative: the symplectic group is transitive on nonzero vectors. There are K−1 such vectors in ker S; P−K have nonzero Sc in im S²; V−P have Sc outside im S² but c in ker S². For the preimage count P only length-two chains contribute to the rank of the map ker S² → V_space/im S² induced by S. This gives the three weights.

**Rank update.** In the relevant bilinear form, U=S² is alternating and self-adjoint. The update U+dd* raises its rank by one if d is outside im U: the functional d* is then nonzero on ker U, and the new kernel is ker U∩ker d*. If d=Uz, the update is U(I+zd*); the factor is invertible since d*(z)=⟨z,Uz⟩=0. In either parity, a nonzero d is exactly the nonalternating case by the physical diagonal test.

**Asymptotic.** Set xⱼ=bⱼ−m/4, so Σxⱼ=0. The centralizer product factor is uniformly bounded above and below by positive constants. After factoring out the common |Sp_m(2)|·2^(−m²/8−m/2), the shape weights are comparable to 2^(−Σxⱼ²/2). Multiplying by 2^b₁ or 2^(b₁+b₂) shifts the Gaussian weight by a bounded linear tilt and contributes respectively 2^(m/4) or 2^(m/2) to its scale. The remaining sums are bounded above by a convergent lattice Gaussian and below by one balanced even b-vector with entries within 2 of m/4 (distribute m/2 units as evenly as possible among four ordered slots, then double). Subtractions of 1 do not change these bounds for large m. This gives the alternating fraction 2^(−m/4+O(1)) in both cases. The same Gaussian domination gives rank(G)=m/2−O_p(1), with uniform quadratic tails for the rank deficit, since r=m/2+x₃+x₄ and the rank update is at most one.

This is a finite marked matrix/tournament dictionary and an asymptotic over labeled inputs. It does not imply an absolute shtuka or settle Gilbreath.

## Replay

Run the following JavaScript with Node. It exhausts every labeled graph through seven vertices, testing the original A⁴ and comparing the joint law by rank and diagonal. This is 2,131,019 input graphs across sizes 1–7.

```js
const pow=k=>1n<<BigInt(k);
function sp(m){let z=pow((m/2)**2);for(let j=1;j<=m/2;j++)z*=pow(2*j)-1n;return z;}
function central(a){
 const m=a.reduce((s,x,i)=>s+(i+1)*x,0);
 const b=a.map((_,i)=>a.slice(i).reduce((s,x)=>s+x,0));
 return pow((m+b.reduce((s,x)=>s+x*x,0))/2-a.reduce((s,x)=>s+x*(x+1)/2,0))*a.map(sp).reduce((s,x)=>s*x,1n);
}
function theory(n){
 const odd=n%2,m=n-odd,tot=sp(m),out=Array.from({length:n+1},()=>[0n,0n]);
 for(let d=0;8*d<=m;d++)for(let c=0;6*c+8*d<=m;c++)for(let b=0;4*b+6*c+8*d<=m;b++){
  const a=[m-4*b-6*c-8*d,2*b,2*c,2*d],r=2*c+4*d;
  const C=central(a);if(tot%C)throw Error("orbit");
  const W=tot/C,K=pow(a.reduce((s,x)=>s+x,0)),I=pow(a[2]+a[3]),V=pow(m-r),P=V/pow(a[1]);
  const add=(rank,delta,weight,den=1n)=>{const v=W*weight;if(v%den)throw Error("mark");out[rank][delta]+=v/den;};
  if(odd){add(r,0,1n);add(r,1,I-1n);add(r+1,1,K-I);}
  else{const den=pow(m)-1n;add(r,0,K-1n,den);add(r,1,P-K,den);add(r+1,1,V-P,den);}
 }
 return out;
}
function brute(n){
 const pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 const A=Array(n).fill(0),B=A.slice(),basis=A.slice(),out=Array.from({length:n+1},()=>[0n,0n]);
 function dot(x,y){let v=x&y;v^=v>>4;v^=v>>2;v^=v>>1;return v&1;}
 function visit(k){
  if(k<pairs.length){const [i,j]=pairs[k];visit(k+1);A[i]^=1<<j;A[j]^=1<<i;visit(k+1);A[i]^=1<<j;A[j]^=1<<i;return;}
  for(let i=0;i<n;i++){let x=0;for(let j=0;j<n;j++)x|=dot(A[i],A[j])<<j;B[i]=x;}
  for(let i=0;i<n;i++)for(let j=i;j<n;j++)if(dot(B[i],B[j]))return;
  let d=0,r=0;basis.fill(0);
  for(let i=0;i<n;i++){
   d|=(B[i]>>i)&1;
   let x=B[i];while(x){const j=31-Math.clz32(x);if(basis[j])x^=basis[j];else{basis[j]=x;r++;break;}}
  }
  out[r][d]++;
 }
 visit(0);return out;
}
for(let n=1;n<=7;n++){let t=theory(n),b=brute(n);if(t.toString()!==b.toString())throw Error([n,t,b]);console.log(n,t.filter(x=>x.some(Boolean)).map(x=>x.map(String)));}

```
