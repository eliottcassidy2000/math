# Constant-total binary loads still recover the physical tournament seam

The [full-cube Walsh bank](https://github.com/eliottcassidy2000/math/commit/c787e8437ca53b5e0a756990064a6aa246205fe6) allows the number of loaded children to vary. Here **every setting loads exactly \(k\) children**, for any fixed \(2\le k\le m-2\). This removes \(m\) continuous quadratic degrees of freedom, but the seam coefficients are not arbitrary real numbers: each is a known magnitude times an arrow sign.

**Result.** With \(m\ge5\) and arbitrary known positive integer child sizes, two drive pairs, \((1,i)\) and \((1,i^2)\) on child \(i\), recover the entire seam using at most \(4m(m-3)\) physical reads. Errors smaller than \(1/4\) per read are allowed in this integer normalization. For equal child sizes, the first pair alone suffices when \(m\ge6\), with a genuine alias at \(m=5\) in the arbitrary-affine-nuisance model. At \(m=4\), the two specified pairs have an exact size-dependent exception; the third pair \((1,i^3)\) always repairs it.

## Four settings on a slice

For the [loaded cubic skew observable](https://github.com/eliottcassidy2000/math/commit/73d65d0f15e4c319b4dc75d86e0eec9006ee002c), pure squares on binary loads reduce to linear terms. With \(u_i=1\) and receiving drive \(v\), the coefficient on the unordered pair \(ij\) is
\[
 C^v_{ij}= n_i n_j (v_j-v_i)(B_{ij}-B_{ji}).
\]
All other coefficients can be arbitrary affine nuisance terms. The notation is symmetric under exchanging \(i,j\).

For disjoint pairs \((a,b)\) and \((c,d)\), fix \(k-2\) loaded children outside those four and select one loaded child from each pair. The four observations with signs \(+,-,-,+\) give
\[
 C_{ac}-C_{ad}-C_{bc}+C_{bd}.
\]
Everything else cancels, including interactions with the fixed loaded children. One need only take the following independent set of rectangles: using anchors 1 and 2, take \(C_{ij}+C_{12}-C_{1i}-C_{2j}\) for \(3\le i<j\le m\), and \((C_{1i}-C_{2i})-(C_{13}-C_{23})\) for \(4\le i\le m\). Their number is \(\binom{m-2}{2}+m-3=m(m-3)/2\). If all vanish, choose \(a_1+a_2=C_{12}\), \(a_1-a_2=C_{13}-C_{23}\), and \(a_i=C_{1i}-a_1\); then \(C_{ij}=a_i+a_j\) throughout. Conversely, such a star array is invisible: its quadratic on this slice equals \((k-1)\sum_i a_i\ell_i\). This is the exact quotient by affine nuisance, a degree-two instance of the [harmonic slice viewpoint](https://arxiv.org/abs/1406.0142).

With integer drives, each rectangle lies in a known congruence class modulo \(2g\), where \(g\) is the gcd of its four known edge magnitudes. Noise less than \(g/4\) per observation moves the signed sum by less than \(g\); round to that congruence class. In particular \(1/4\) works uniformly without assuming any model for the underlying internal tournament. This is a sufficient tolerance, not a claimed minimax threshold.

## Two drives close the continuous ambiguity except for a constant

Suppose two seams give the same rectangles for both \(v_i=i\) and \(v_i=i^2\). Let \(D_{ij}\) be their difference of coefficients for the first drive. It is a star array \(a_i+a_j\). The second difference is \((i+j)(a_i+a_j)\), also a star array. Subtracting the star part \(i a_i+j a_j\) shows that \(i a_j+j a_i\) is a star array. Its rectangle equation implies
\[
 \frac{a_a-a_b}{a-b}+\frac{a_c-a_d}{c-d}=0
\]
whenever the two pairs are disjoint. So a secant slope changes sign across every edge of the disjoint-pair graph.

For \(m\ge5\) every pair belongs to an odd cycle: for example \(12,34,15,23,45,12\), with the endpoints relabeled as needed. This is a Petersen five-cycle on any five available indices. Thus every slope is zero, and \(D\) is constant. A nonzero constant would require *every* edge to flip and every \(n_in_j(j-i)\), for \(i<j\), to be the same. On four indices \(a<b<c<d\), the equality of the opposite products would require \((b-a)(d-c)=(c-a)(d-b)\), because the four multiplicities cancel. The right side is strictly larger. So the two seams coincide.

This also gives a decoder without searching all tournaments. Solve the linear rectangle systems jointly using the known multiplier \(i+j\). Their real homogeneous kernel consists of constants in the first coefficient array: constants indeed survive both drives. The two allowed signs of any one edge give at most two choices of the remaining constant, and precisely one of those agrees with every allowed magnitude.

## Small seams and one-drive equal-size threshold

**Four children.** The disjoint-pair equations for the two drives give \(a_1=a_4=P\), \(a_2=a_3=Q\). If \(P+Q\ne0\), the four cross coefficients have the same nonzero magnitude; their opposite products again contradict \(1\cdot1\ne2\cdot2\) after cancelling sizes. Thus \(P+Q=0\). The only possible nonzero difference is an opposite change on edges 14 and 23, and it occurs exactly when \(3n_1n_4=n_2n_3\). For example sizes \((1,1,3,1)\) admit the two flips. This is indistinguishability *modulo arbitrary affine nuisance*, not a claim of an actual two-drive collision with the exact physical nuisance coefficients. The cubic drive distinguishes the flips, since its multipliers relative to the linear drive are \(1^2+1\cdot4+4^2=21\) and \(2^2+2\cdot3+3^2=19\); the two weighted differences no longer form a star array. A fixed level on three children has no mixed rectangle and does not give this readout.

**Equal sizes.** Normalize a difference for \(v_i=i\) by \(2n_1^2\). A disappearing difference must be \(a_i+a_j\in\{0,\pm(j-i)\}\) for \(i<j\). On three indices, the first three edge values fix the first three \(a_i\). Each next \(a_j\) has at most three options, from its edge to vertex 1. Exhausting this recursion through six indices gives respectively 27, 13, 3, 1 candidates at sizes 3–6, including zero. The nonzero size-five vectors are \(\pm(-2,1,0,-1,2)\). At size six all six \(a_i\) vanish, and each subsequent consecutive six-set has the same difference rule, so every \(a_i\) vanishes for all \(m\ge6\). This is an exact finite base certificate, not a statistical test.

## Replay and sources of the test

The replay exhausts the small equal-size gauge, checks all \(4^4=256\) size vectors with entries 1–4 for the four-child exception, and computes 2,862 rectangles directly from cubic matrix readings on substituted tournaments. It uses every permitted load level for \(4\le m\le11\), three drives, and arbitrary sampled internal edges.

Archive draws: [September Petersen/Fano conversion](https://github.com/eliottcassidy2000/math/commit/1e9a37b2e5372520b59b1ef48d46611c285c269d) suggested transporting an alternating obstruction around an odd disjoint-pair cycle; [the two-point secant comparison](https://github.com/eliottcassidy2000/math/commit/961830def192ab631565fbad6782f38bb8daa63a) suggested tracking the marked slope rather than treating all second-order arrays as interchangeable; [the earlier fixed-size deck split](https://github.com/eliottcassidy2000/math/commit/9236511148700ffdce573cf834582300d8378735) suggested using four swaps that preserve the actual selected-vertex budget. This is a finite loaded reader, not an unmarked motif or raw spectral invariant.

```js
function census(m){
 const opts=d=>[-d,0,d], out=[];
 for(const ab of opts(1))for(const ac of opts(2))for(const bc of opts(1)){
  function rec(A){if(A.length===m){out.push(A);return;}const i=A.length;
   for(const s of opts(i)){const a=2*s-A[0];if(A.every((b,j)=>[0,-2*(i-j),2*(i-j)].includes(a+b)))rec([...A,a]);}
  }
  rec([ab+ac-bc,ab+bc-ac,ac+bc-ab]);
 }
 return out;
}

const rg=n=>Array.from({length:n},(_,i)=>i),eq=(a,b)=>{if(a!==b)throw Error(a+" != "+b)};
function anchors(m){
 const L=[];
 for(let i=2;i<m;i++)for(let j=i+1;j<m;j++) L.push([i,1,j,0]); // ij+12-i1-2j
 for(let i=3;i<m;i++) L.push([i,2,0,1]); // i1+32-i2-31
 return L;
}
const coefficient=(D,[a,b,c,d])=>D[a][c]-D[a][d]-D[b][c]+D[b][d];
for(let m=3;m<=8;m++)eq(census(m).length,[27,13,3,1,1,1][m-3]);
function countGauge4(n){
 const e=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],A=anchors(4);
 let count=0;
 for(let m=0;m<3**6;m++){
  let x=m;
  const M=rg(4).map(()=>Array(4).fill(0)),N=rg(4).map(()=>Array(4).fill(0));
  for(const [i,j] of e){const y=(x%3-1)*n[i]*n[j]*(j-i);x=Math.floor(x/3);M[i][j]=M[j][i]=y;N[i][j]=N[j][i]=y*(i+j+2);}
  if(A.every(a=>!coefficient(M,a)&&!coefficient(N,a)))count++;
 }
 return count;
}
let massCases=0;
for(let i=1;i<=4;i++)for(let j=1;j<=4;j++)for(let k=1;k<=4;k++)for(let l=1;l<=4;l++){
 eq(countGauge4([i,j,k,l]),3*i*l===j*k?3:1);massCases++;
}
let seed=1232;const r=n=>((seed=(Math.imul(1664525,seed)+1013904223)>>>0)>>>8)%n;
let checked=0;
for(let m=4;m<=11;m++)for(let k=2;k<=m-2;k++){
 const n=rg(m).map(()=>1+r(3)),C=n.flatMap((a,i)=>Array(a).fill(i)),N=C.length;
 const S=rg(m).map(()=>Array(m).fill(0)),A=rg(N).map(()=>Array(N).fill(0));
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){S[i][j]=r(2);S[j][i]=1-S[i][j];}
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){A[i][j]=C[i]===C[j]?r(2):S[C[i]][C[j]];A[j][i]=1-A[i][j];}
 for(let h=1;h<=3;h++){
  const V=C.map(i=>(i+1)**h),U=C.map(()=>1);
  const dot=(p,q)=>p.reduce((s,x,i)=>s+x*q[i],0);
  function F(P){
   const L=new Set(P),mul=x=>A.map((row,i)=>dot(row,x)+(L.has(C[i])?x[i]:0));
   const cube=x=>mul(mul(mul(x)));
   return dot(U,cube(V))-dot(V,cube(U));
  }
  const D=rg(m).map((i)=>rg(m).map(j=>n[i]*n[j]*((j+1)**h-(i+1)**h)*(S[i][j]-S[j][i])));
  for(const X of anchors(m)){
   const [a,b,c,d]=X,R=rg(m).filter(i=>!X.includes(i)).slice(0,k-2);
   const G=(i,j)=>F([...R,i,j]);
   eq(G(a,c)-G(a,d)-G(b,c)+G(b,d),coefficient(D,X));checked++;
  }
 }
}
console.log([massCases,checked]);
```
