# Exact count of dyadic Petersen projection centers over every binary field

December 10, 2026. [The minimal-field construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796879764766609) found 144 admissible projection centers over \(\mathbb F_{16}\) and 12,960 over \(\mathbb F_{32}\). Their exact count for every \(q=2^f\) is
\[
 \boxed{\
 C(q)=
 \begin{cases}
 (q-4)(q^2-20q+76),& f\text{ even},\\
 (q-2)(q-8)(q-14),& f\text{ odd}.
 \end{cases}}
\]
A center is a Lagrangian line disjoint from every secant to the ten duad points of the tetrahedral model. For \(q\ge16\) there are \((q-9)C(q)\) charts with two specified duads normalized to labels 0 and 1, as each center allows \(q+1-10=q-9\) poles and the two labels then fix the affine coordinate. The exceptional field dependence is the parity of the extension degree, not a congruence coincidence in the first two examples.

## The set of linear exclusions

Label the four basis vectors by the single bits in \(\mathbb F_2^4\), and take the ten projective points of Hamming weight one or two, as in the [dyadic tetrahedral model](harmonic_petersen_characteristic_two_tetrahedral_singular_locus_20261210.md). The symplectic form has all off-diagonal entries one. A line with Plücker coordinates \(p_{12},p_{13},p_{14},p_{23},p_{24},p_{34}\) is Lagrangian iff their sum is zero and the Plücker quadric vanishes. Eliminating \(p_{34}\) leaves a five-coordinate quadratic form
\[
 Q(v)=v_1(v_1+\cdots+v_5)+v_2v_5+v_3v_4.
\]
Meeting a fixed secant is a single linear equation in these coordinates: pair its Plücker vector with the complementary Plücker coordinates. The 45 pairs give 25 distinct secants and exactly 25 distinct hyperplanes after restriction to the five-coordinate space. All are defined over \(\mathbb F_2\); they can be enumerated before choosing the extension field.

Now compute the inclusion–exclusion intersection lattice over \(\mathbb F_2\). Start with coefficient 1 on the full five-space; for a new hyperplane \(H\), keep each coefficient \(m(U)\) and additionally add \(-m(U)\) to \(U\cap H\). Extending scalars commutes with all these intersections. The nonzero aggregate coefficients, grouped by vector dimension \(d\), half the rank \(r\) of the polar form, and type of the quadratic restriction, are:

| \(d\) | \(r\) | Type | Total inclusion–exclusion coefficient |
|---:|---:|---|---:|
| 5 | 2 | nonzero on radical | 1 |
| 4 | 2 | split | −10 |
| 4 | 1 | nonzero on radical | −15 |
| 3 | 1 | split | 90 |
| 3 | 1 | nonzero on radical | 100 |
| 3 | 0 | nonzero on radical | 30 |
| 2 | 1 | split | −360 |
| 2 | 1 | nonsplit | −40 |
| 2 | 0 | zero | −120 |
| 2 | 0 | nonzero on radical | −300 |
| 1 | 0 | zero | 720 |
| 1 | 0 | nonzero on radical | 544 |

The zero-dimensional intersections contribute no projective point. The rank and type of a restriction are read entirely on the at most 32 vectors of the \(\mathbb F_2\)-subspace.

## Counting a quadratic restriction after scalar extension

If the form is nonzero on its polar radical, one radical coordinate has a nonzero square coefficient; prescribing the others determines this coordinate uniquely. Thus there are \(q^{d-1}\) zero vectors. If the form vanishes identically the answer is \(q^d\). Otherwise it descends to a nondegenerate form of dimension \(2r\); the standard pair decomposition (or summing quadratic characters on each symplectic plane) gives
\[
 q^{d-1}+\sigma(q-1)q^{d-r-1}
\]
zero vectors, where \(\sigma=1\) in the split case and \(\sigma=(-1)^f\) for the type nonsplit over \(\mathbb F_2\). For the sole nonsplit dimension-two row this just says the two roots of \(X^2+X+1\) are present exactly at even \(f\). Subtract one and divide by \(q-1\) to count projective zeros.

Substituting the table gives \(q^3-24q^2+156q-264-40(-1)^f\), which factors as displayed. For a check the center counts at \(q=2,4,8,16,32,64\) are \(0,0,0,144,12960,173520\). In particular the entire parity contribution comes from the nonsplit binary restriction, not from separately adjusting any low-field count.

The normalized chart count has no hidden duplication: if two projections gave the same distinct Petersen labels, uniqueness of the cubic stress implies the ratios of their pole values have constant product on every edge. Along an odd cycle that forces all ratios equal, and connectivity propagates the equality. Since the ten points span, the two pole forms differ only by common scale and the same is true of the numerator forms. Thus they gave the same center and pole.

## Exact finite replay of the table


```js
const verify=()=>{
const parity=n=>{let v=0;while(n){n&=n-1;v^=1;}return v;};
const bit=(n,i)=>(n>>i)&1, pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const wedge=(a,b)=>pairs.reduce((p,[i,j],k)=>p+((bit(a,i)*bit(b,j)^bit(b,i)*bit(a,j))<<k),0);
const points=[1,2,4,8,3,5,9,6,10,12],forms=new Set(),lines=new Set();
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){
  const l=wedge(points[i],points[j]);lines.add(l);const reverse=Array.from({length:6},(_,k)=>bit(l,k)<<(5-k)).reduce((a,b)=>a+b,0);
  forms.add((reverse&31)^(bit(reverse,5)?31:0));
}
const qbit=v=>bit(v,0)*parity(v)^bit(v,1)*bit(v,4)^bit(v,2)*bit(v,3);
const full=(1n<<32n)-1n, members=U=>Array.from({length:32},(_,i)=>i).filter(i=>(U>>BigInt(i))&1n);
let D=new Map([[full,1]]);
for(const l of forms){let H=0n;for(let i=0;i<32;i++)if(!parity(i&l))H|=1n<<BigInt(i);const C=new Map(D);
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
