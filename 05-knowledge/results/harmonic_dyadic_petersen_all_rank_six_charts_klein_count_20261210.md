# Counting all rank-six dyadic Petersen charts, including the smooth ones

December 10, 2026. The [Lagrangian center census](https://app.slack.com/archives/C0CR5PHT4LR/p1796879798100299) counts singular dyadic Petersen label charts. A stress rank drop is a different event. Replace the Lagrangian quadric section by the full Klein quadric: the resulting projection count gives *all* balanced rank-six charts, and comparison with the Lagrangian count separates harmless jumps from actual singularities.

For \(q=2^f\), let \(D(q)\) count projective lines in \(\mathbb P^3(\mathbb F_q)\) that miss every secant among the ten tetrahedral duad points. The exact answer is
\[
 \boxed{
 D(q)=\begin{cases}
 (q-2)(q-8)(q^2-14q+51),&f\text{ odd},\\
 (q-4)(q^3-20q^2+127q-226),&f\text{ even}.
 \end{cases}}
\]
For \(q\ge16\), with two specified duad labels normalized to 0 and 1, the number of balanced charts whose stress has rank six is \((q-9)D(q)\). Exactly \((q-9)C(q)\) are singular, where \(C(q)\) is the Lagrangian count. At \(q=16\), there are 65,688 rank-six normalized charts, of which 1,008 are singular and 64,680 smooth. At \(q=32\) the corresponding total is 10,383,120, with 298,080 singular. This counts the rank-six stratum only; there are also balanced rank-eight charts.

## Why every marked rank-six chart is tetrahedral

In the two-rail presentation, the equation at each outer vertex expresses the corresponding inner coordinate of any kernel vector in terms of the outer coordinates, since the spoke stress is nonzero. The kernel therefore has dimension at most five; alternation makes its dimension even. It contains the vectors 1 and \(a\), so the only possibilities for an injectively marked Petersen chart are nullity two and four.

At nullity four choose a kernel basis starting with \(1,a\) and regard its ten evaluations as projective points. They are distinct because the \(a\)'s are distinct. They span projective 3-space because the basis vectors are independent. The three neighbors of each vertex are collinear by the nonzero local stress relation. The [tetrahedral chart argument](harmonic_petersen_universal_balanced_smoothness_symplectic_desargues_20261210.md) now uses only collinearity: the four points indexed by \(i5\) span, and every other point lies on their connecting line. Triangle collinearity normalizes the coordinates to \(p_{ij}=e_i+e_j,\ e_5=0\). In characteristic two their normalized ratio representation is therefore \(a_{ij}=A(p_{ij})/L(p_{ij})\), with \(A,L\) independent.

Conversely any such ratio with all ten values distinct and denominators nonzero has stress \(T_{ef}=L(p_e)L(p_f)\) on disjoint duads. This is a diagonal rescaling of the characteristic-two adjacency matrix, of nullity four by the triangle-cycle equations. Thus it really is rank six, without requiring a symplectic condition on \(A,L\). Their common kernel is a projection center, and the distinct projective ratios mean precisely that it misses all secants. Each center offers \(q+1-10=q-9\) poles. Normalizing two labels then fixes the affine coordinate. There is no duplication: if two pole forms give the same labeling, uniqueness of stress makes their vertexwise ratios have constant product on every edge. Connectivity and an odd cycle make all those ratios equal, so the two pole (and numerator) forms differ only by common scale.

For these charts the extra tangent exists exactly when \(\Omega^{-1}(L,A)=0\). This follows from the [dyadic symplectic tangent calculation](harmonic_petersen_characteristic_two_tetrahedral_singular_locus_20261210.md): the only alternating form orthogonal on disjoint duads is a scalar multiple of \(\Omega\), and \(L\wedge Y+A\wedge B\) can equal a nonzero multiple exactly under the displayed condition. Thus the singular stratum is precisely the Lagrangian subcollection. In particular among rank-six charts the singular fraction is \(C(q)/D(q)\sim 1/q\), not all of them.

## Counting centers on the full quadric

Keep all six Plücker coordinates and the Klein equation \(Q=p_{12}p_{34}+p_{13}p_{24}+p_{14}p_{23}=0\). The ten binary points give 25 distinct hyperplanes to avoid. Inclusion–exclusion on binary subspaces, grouping the nonzero-dimensional restrictions by vector dimension \(d\), half polar rank \(r\), and type, gives the following coefficients:

| \(d\) | \(r\) | Type | Aggregate |
|---:|---:|---|---:|
|6|3|split|1|
|5|2|split|−25|
|4|1|split|120|
|4|2|split|135|
|3|0|zero|−120|
|3|1|split|−1035|
|3|1|nonzero on radical|−170|
|2|0|zero|1260|
|2|1|split|1820|
|2|1|nonsplit|44|
|2|0|nonzero on radical|450|
|1|0|zero|−3440|
|1|0|nonzero on radical|−1120|

For a zero restriction use \(q^d\) zero vectors; for nonzero on radical use \(q^{d-1}\); otherwise use \(q^{d-1}+\sigma(q-1)q^{d-r-1}\), with \(\sigma=1\) for split and \((-1)^f\) for nonsplit. These counts follow by splitting hyperbolic planes, with the only nonsplit row a binary anisotropic plane over \(\mathbb F_2\). Subtract one and divide by \(q-1\) in each row. The sum is \(q^4-24q^3+207q^2-734q+860+44(-1)^f\), giving the boxed factors. The first nonzero center counts, for \(q=16,32,64\), are \(9384,451440,11287560\).

## Binary flat replay


```js
const verify=()=>{
const parity=n=>{let v=0;while(n){n&=n-1;v^=1;}return v;};
const bit=(n,i)=>(n>>i)&1, pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const wedge=(a,b)=>pairs.reduce((p,[i,j],k)=>p+((bit(a,i)*bit(b,j)^bit(b,i)*bit(a,j))<<k),0);
const points=[1,2,4,8,3,5,9,6,10,12],forms=new Set(),lines=new Set();
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){
  const l=wedge(points[i],points[j]);lines.add(l);const reverse=Array.from({length:6},(_,k)=>bit(l,k)<<(5-k)).reduce((a,b)=>a+b,0);
  forms.add(reverse);
}
const qbit=v=>bit(v,0)*bit(v,5)^bit(v,1)*bit(v,4)^bit(v,2)*bit(v,3);
const full=(1n<<64n)-1n, members=U=>Array.from({length:64},(_,i)=>i).filter(i=>(U>>BigInt(i))&1n);
let D=new Map([[full,1]]);
for(const l of forms){let H=0n;for(let i=0;i<64;i++)if(!parity(i&l))H|=1n<<BigInt(i);const C=new Map(D);
  for(const [U,n] of D){const V=U&H;C.set(V,(C.get(V)??0)-n);}
  D=new Map([...C].filter(([,m])=>m!==0));
}
const classes={};
for(const [U,n] of D){const S=members(U),R=S.filter(v=>S.every(w=>(qbit(v^w)^qbit(v)^qbit(w))===0));
 const d=Math.log2(S.length),r=(d-Math.log2(R.length))/2,h=R.some(qbit),z=S.filter(x=>!qbit(x)).length;
 if(!d)continue;const type=r===0?(h?"rad":"zero"):(h?"rad":z>S.length/2?"plus":"minus");
 const key=[d,r,type].join(",");classes[key]=(classes[key]??0)+n;
}
function count(f){const q=2n**BigInt(f);let result=0n;for(const [key,c] of Object.entries(classes)){const [dd,rr,t]=key.split(","),d=BigInt(dd),r=BigInt(rr);let zero=t==="zero"?q**d:q**(d-1n);if(t==="plus"||t==="minus")zero+=(t==="minus"&&f%2?-1n:1n)*(q-1n)*q**(d-r-1n);result+=BigInt(c)*(zero-1n)/(q-1n);}return String(result);}
return {forms:[...forms].sort((a,b)=>a-b),lines:lines.size,flats:D.size,classes,counts:[1,2,3,4,5,6,7,8].map(count)};
};
console.log(verify());
```
