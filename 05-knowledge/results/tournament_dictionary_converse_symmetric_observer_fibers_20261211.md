# Converse-symmetric observers have exact ternary attachment fibers

**PROVED.** Let a known n-vertex tournament have a specified converse involution J, so J is a vertex permutation with J²=I and JAJ=−A for its skew adjacency A. Write n=2m+ε, ε∈{0,1}. Using all symmetric physical observers Jw=w, the marked reversed-arc *spectral differences* have exactly **3^m distinct attachment records**. A record with e equal-sign pairs has exactly **2^(e+ε)** binary attachments. Neither the higher odd moments nor more symmetric observers can reduce that fiber. The first odd moments already suffice if the symmetric bank spans its sheet.

## Two sheets and the readout

A converse involution cannot fix two vertices: the directed arc between them could not reverse. It therefore has m exchanged vertex pairs and ε fixed vertices. Let U and V be its + and − real eigenspaces, of dimensions m+ε and m. Anticommutation makes A interchange the two sheets. For even n it is invertible, and for odd n its rank is n−1, by the [mod-two argument for the marked arc probe](shannon_rule30_marked_spectral_arc_probes_20261211.md). In either case A maps U onto V. Symmetric sign observers span U, since their independent orbit signs can be flipped one at a time. Thus all first moments wᵀAv for these signs recover exactly P_V v. Higher odd moments still ignore P_U v because they interchange the sheets, so they add nothing once P_V v is known.

In each exchanged pair (i,J i), the difference v_i−v_(Ji) is −2,0 or 2. The nonzero cases identify both signs; zero leaves the common sign free. The fixed coordinate, if any, is free. This gives the exact fibers. For a uniform attachment, e is Binomial(m,1/2), so the symmetric read removes exactly 3m/2 bits of entropy and the mean residual entropy is m/2+ε bits. On any given record, exactly e+ε further ordinary bits are needed and sufficient in the worst case, by reading one coordinate per equal pair and the fixed coordinate. Along the ordinary one-arc edit graph of a fixed fiber, only the fixed coordinate can flip without changing the record. If one additionally allows a paired two-arc edit on each equal pair, the whole fiber becomes the dimension-(e+ε) cube. These are two different physical move sets.

## Small physical banks on both sheets

Let the nonzero frequency blocks of A² have dimensions 2d_i. Each is split by J into two d_i-dimensional halves because A is an intertwining isomorphism. In each half the symmetric signs are projections of independent orbit signs scaled by their orbit norms. The [physical sign-bank bound](tournament_dictionary_spectral_arc_sign_observer_banks_20261211.md) applies after that invertible scaling: m_obs=ceil(log₂(1+Σ_i(2^d_i−1))) observers suffice for this one-sheet read. This is at most ceil(log₂(1+s)) for s simple nonzero frequencies. For the complementary observation use opposite signs on each exchanged pair. At odd n, fix the observer sign to +1 at the fixed vertex: its contribution to each odd moment is known from P_V v, and subtracting it realizes the antisymmetric observer without any nonphysical zero column. A second bank of the same bound then recovers P_U v modulo the kernel. The possible antipodal binary kernel pair still needs just one named bit. At even n, no bit is needed.

Nothing here asserts that the **two full spectra** per observer have the same fibers as their difference. The result isolates the exact quotient of the linear read.

## Independent archive transfers and next test

[S71's named involutions](../../00-navigation/S71.md) motivated keeping the involution, not its product or rank alone. [S143's C5 and converse census](../../00-navigation/S143.md) distinguishes an actual converse mark from ordinary or spectral class count: a convenient marked involution is part of the input, not an invariant vertex labeling. [S238's actual-action versus positive-word distinction](../../00-navigation/S238.md) supplied the paired-edit hostile: the two-arc moves needed to navigate the cube are not ordinary single-arc edges within the fiber. These are literal transfers of the named-action and loss tests, not an identification of spectral sheets with Hecke or Frobenius packets. A next decisive test is to classify which full paired spectra can further split the symmetric-sheet fibers, with some smaller environments fixed first.

## Replay (Node.js)

```js
const dot=(a,b)=>a.reduce((s,z,i)=>s+z*b[i],0);
for(let n=2;n<=9;n++)for(const style of [0,1]){
 const m=Math.floor(n/2),fix=n%2;
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>Math.sign(j-i)));
 if(style){for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const a=n-1-j,b=n-1-i;if(i*n+j>a*n+b)continue;
  const z=((i*i+j*j+i*j+3*i+7*j+style)%11)<5?-1:1;
  A[i][j]=A[a][b]=z;A[j][i]=A[b][a]=-z;
 }}
 const mult=v=>A.map(r=>dot(r,v));
 // These sign vectors span the J-invariant space (one independent sign per orbit).
 const w=Array(n).fill(1),obs=[w];
 for(let i=0;i<m+fix;i++){let u=w.slice();u[i]=-1;u[n-1-i]=-1;obs.push(u);}
 const bucket=new Map();
 for(let b=0;b<2**n;b++){
  const v=Array.from({length:n},(_,i)=>b>>i&1?1:-1);
  const key=obs.map(w=>dot(w,mult(v))).join();
  const mark=Array.from({length:m},(_,i)=>v[i]-v[n-1-i]).join();
  if(bucket.has(key)&&bucket.get(key).mark!==mark)throw Error("collision");
  const o=bucket.get(key)??{mark,count:0,e:Array.from({length:m},(_,i)=>v[i]===v[n-1-i]).filter(Boolean).length};
  o.count++;bucket.set(key,o);
 }
 if(bucket.size!==3**m||[...bucket.values()].some(z=>z.count!==2**(z.e+fix)))throw Error(n);
}
console.log("16 converse-symmetric boards, 2040 attachments");
```

The replay covers 16 converse-symmetric parents and 2,040 attachments, using only the first odd moment of explicit spanning sign banks. The rank and fiber proof is all-order.
