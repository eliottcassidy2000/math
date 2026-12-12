# Hidden spectrum of the Hoffman–Singleton negative-packet graph

The 1,750 triangles form a graph R: a triangle u is adjacent to t when u lies entirely in the 90 negative sites of the canonical inverse row for t. [Euler's local formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797069610147559) and [Littlewood's packet description](https://github.com/eliottcassidy2000/math/commit/5952a10dbd35a4612d83f3798da9c864e4d790c4) give this undirected 30-regular graph. The full and visible spectra have the following exact split, with visible meaning im(C^T) and hidden meaning ker(C) for the 525 by 1750 demand incidence C.

| Eigenvalue | Visible dimension | Hidden dimension | Total |
|---:|---:|---:|---:|
| -10 | 0 | 105 | 105 |
| -7 | 250 | 0 | 250 |
| -5 | 0 | 84 | 84 |
| 0 | 0 | 828 | 828 |
| 2 | 125 | 0 | 125 |
| 5 | 126 | 0 | 126 |
| 10 | 0 | 231 | 231 |
| 30 | 1 | 0 | 1 |

In particular **not one eigenvalue is shared by the visible and hidden parts**. The actual three-chart demand space can be recovered as a spectral subspace of the unmarked packet graph: retain just the eigenspaces for -7, 2, 5, 30. No incidence labels are needed for that spectral separation, though this does not reconstruct the individual physical charts.

## Proof and exact certificate

Put K=CC^T-10I. For t let v_t be its 0/1 demand indicator. The negative patch has indicator
```
h_t = 1 + 5 v_t + (5/2) K v_t - (1/2) K² v_t.
```
Each negative patch is partitioned by exactly the 30 neighbor triangles, as checked in the replay, so C R has columns h_t. It follows that on the visible nonconstant K-bands the operator transfers the polynomial 5+(5/2)K-(1/2)K². On the K eigenvalues -3,0,5,6 it gives -7,5,5,2. Their multiplicities 250,84,42,125 are the [Gram bands](https://github.com/eliottcassidy2000/math/commit/7da9a9909cb5d228cc61ff7b1183309b9ca8bb6e); the regular constant contributes 30 once. The remaining space is invariant because R is symmetric.

For the full spectrum, the replay makes the sparse unsigned K graph from triangle incidence and obtains R literally by testing which triangle lies wholly in each patch. The five physical automorphisms from [the chart orbit computations](https://github.com/eliottcassidy2000/math/commit/d7282602942485e00cc5924e1965d7289c04a674) induce genuine packet-graph automorphisms, whose orbit on triangle 0 has all 1750 vertices. Rooted refinement gives a 12-cell equitable quotient; this suggests the eight distinct eigenvalues but is not needed as a black-box computation. Instead the code verifies directly that the product of (R-lambda I) over the eight proposed eigenvalues annihilates one root unit vector. Transitivity then certifies annihilation on the entire space. Finally the rational spectral projector for lambda is the product of the other seven shifts divided by the corresponding product of differences. All its diagonal entries agree, so multiplying the root diagonal by 1750 gives its exact integral multiplicity. The replay does this with BigInt, no floating-point thresholds.

## Integral gluing recovered from the unmarked packet graph

Let W=(im_Q C^T) intersect Z^1750 be the visible integral lattice and U=(ker_Q C) intersect Z^1750 the hidden one. The spectrum separates their rational spaces; it need not separate the integral lattices. The exact gluing group of the split is
```
Z^1750 / (W+U)  ≅  W^*/W  ≅  L / (CC^T) Z^525,
```
where L=C Z^1750 is the **demand** lattice. The first isomorphism comes from orthogonal projection: an integer functional on primitive W extends to the ambient unimodular lattice, so the image of the ambient lattice under projection is W^*, with kernel U. The second uses C restricted to W^*: it maps onto L by that same projection, and is injective on the visible rational subspace. Saturation of C implies saturation of its transpose (their nonzero Smith factors coincide), so W=C^T Z^525 and C(W)=(CC^T)Z^525.

Thus [the previously computed Gram Smith group](https://github.com/eliottcassidy2000/math/commit/7da9a9909cb5d228cc61ff7b1183309b9ca8bb6e) is exactly the missing glue of this 1,750-coordinate spectral decomposition. It is *not* the earlier discriminant of the demand lattice. Its elementary factors are
```
2: (Z/2)^85 + (Z/4)^20 + Z/8 + (Z/16)^104
3: (Z/3)^21
5: (Z/5)^25 + (Z/25)^38 + Z/125
7: (Z/7)^248.
```
Consequently the least denominator of the visible (or hidden) packet-graph projector is lcm(16,3,125,7)=42,000. Over Z_p the split is integral precisely for primes outside {2,3,5,7}. This gives the full obstruction, not only the exponent. In demand coordinates the discriminant pairing on W^*/W is represented by z^T (CC^T)^+ z' modulo Z for z,z' in L: the unique visible lifts are C^T(CC^T)^+z and C^T(CC^T)^+z'. The hidden pairing has the opposite sign by the ambient unimodular gluing.

## The power-basis denominator is not the lattice denominator

Interpolate the projector as a polynomial in the unmarked adjacency R, taking value one on the four visible eigenvalues and zero on the four hidden eigenvalues. Its unique degree-at-most-seven expression is
```
(912324000 R + 72698300 R² - 37537540 R³ - 1715683 R⁴
 + 344843 R⁵ + 9887 R⁶ - 607 R⁷) / 1799280000.
```
This is checked by evaluating the eight eigenvalues. The numerator coefficients have gcd one with the denominator. Since the minimal polynomial of R is monic and integral, any integral polynomial numerator in another representation reduces to degree at most seven without increasing its denominator. Thus 1,799,280,000 is the least denominator **in the power basis**, whereas 42,000 is the least entrywise denominator as a matrix. Their ratio is 42,840.

In particular the prime 17 appears in the polynomial rule but not the lattice glue. The visible -7 and hidden 10 bands coincide modulo 17, so an F_17 polynomial in the reduced adjacency cannot separate them. Yet the integral projector over Z_17 separates the two spaces: the division by 17 takes place on an integer matrix rather than on each polynomial coefficient. No analogous unconditional reconstruction using only the graph over F_17 is claimed.

## Replay
```js

const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a);}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
 e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
 for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5);
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];
function walk(P,Q){if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const pc=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
const em=S.map(R=>R.reduce((s,i)=>s|bits[i],0n)),Y=S.map(R=>R.flatMap(i=>E[i]));
const vm=Y.map(R=>R.reduce((s,i)=>s|(1n<<BigInt(i)),0n));
const C=[],par=Array(350).fill(-1),Q=[0];par[0]=0;
for(const i of Q)for(let j=0;j<350;j++)if(pc(em[i]&em[j])===1&&pc(vm[i]&vm[j])===2){
 if(i<j)C.push([i,j,350+I.get(em[i]&em[j])]);
 if(par[j]<0){par[j]=1-par[i];Q.push(j);}
 if(par[i]===par[j])throw Error('parity');
}
if(S.length!==350||C.length!==1750||Q.length!==350)throw Error('chart size');

const B=Array.from({length:525},()=>[]);
for(const t of C)for(const i of t)for(const j of t)if(i!==j)B[i].push(j);
if(B.some(R=>R.length!==20||new Set(R).size!==20))throw Error('state adjacency');
const A2=C.map(t=>{
 const V=Array(525).fill(0);for(const i of t)V[i]=1;
 const mul=R=>B.map(S=>S.reduce((s,i)=>s+R[i],0));const U=mul(V),W=mul(U);
 const good=V.map((x,i)=>1+5*x+(5*U[i]-W[i])/2);
 if(good.some(x=>x!==0&&x!==1)||good.reduce((a,b)=>a+b,0)!==90)throw Error('patch');
 return C.flatMap((R,i)=>R.every(v=>good[v])?[i]:[]);
});
if(A2.some((R,i)=>R.length!==30||R.includes(i)||R.some(j=>!A2[j].includes(i))))throw Error('packet graph');
let p=Array(1750).fill(0);p[0]=1;
const refine=()=>{
 const D=new Map();let out=[];
 for(let i=0;i<1750;i++){
  const k=p[i]+':'+A2[i].map(x=>p[x]).sort((a,b)=>a-b).join(',');
  if(!D.has(k))D.set(k,D.size);out.push(D.get(k));
 }
 return [out,D.size];
};
for(let k=2;;){const [R,n]=refine();p=R;if(n===k)break;k=n;}
const q=1+Math.max(...p),V=Array.from({length:q},(_,i)=>p.indexOf(i)), sizes=p.reduce((a,b)=>{a[b]++;return a;},Array(q).fill(0));
const T=V.map(i=>A2[i].reduce((a,j)=>{a[p[j]]++;return a;},Array(q).fill(0)));
const Z=[];
let x=V.map(i=>i===0?1n:0n);
for(let i=0;i<=q;i++){Z.push(x.map(String));x=T.map(R=>R.reduce((s,a,j)=>s+BigInt(a)*x[j],0n));}
console.log({q,sizes,moments:Z.map(R=>R[0]).slice(0,15)});


const gg=["00010203040m0n0o0k0l0j0f0g0h0i0b0c0d0e0a08090506070z101112130u0v0w0x0y0p0q0r0s0t191a1b1c1d1415161718","000115080z0f0g1c030x0r0t0e0d0c05060w0n1d0k0l130i160p0q0a0s0b0u100h0912040v180y0m19020o1b11141a17070j","00040302010c0b0a0e0d0o0n0m0l0k06050908070i0h0g0f0j191d1c1b1a0u0y0x0w0v14181716150p0t0s0r0q0z13121110","07060509080g0f0j0i0h00040302010e0d0c0b0a0n0m0l0k0o14181716150r0q0p0t0s131211100z1a191d1c1b0x0w0v0u0y","0100040y0v0j0f1b0l170d0s0n0o11070r0h12061c0a0b16091a0p1d0k05150z18080m0q140t0g0e020u030w0x1019130c0i"].map(s=>s.match(/../g).map(x=>parseInt(x,36)));
const edgeId=new Map(E.map(([a,b],i)=>[a*50+b,i]));
const gs=gg.map(g=>E.map(([a,b])=>{const x=g[a],y=g[b],i=edgeId.get(50*Math.min(x,y)+Math.max(x,y));if(i===undefined)throw Error("automorphism");return i;}));

const stateId=new Map(em.map((m,i)=>[m,i]));
const triKey=([i,j,e])=>[Math.min(i,j),Math.max(i,j),e].join(',');
const triId=new Map(C.map((R,i)=>[triKey(R),i]));
const Ts=gs.map(g=>{
 const Q=S.map(R=>stateId.get(R.reduce((s,j)=>s|bits[g[j]],0n)));
 return C.map(([a,b,e])=>triId.get(triKey([Q[a],Q[b],350+g[e-350]])));
});
for(const g of Ts){
 if(new Set(g).size!==1750)throw Error('not a permutation');
 for(let i=0;i<1750;i++)if(A2[i].some(j=>!A2[g[i]].includes(g[j])))throw Error('not a graph automorphism');
}
const O=[0],seen=new Set(O);
for(const i of O)for(const g of Ts){const j=g[i];if(j===undefined)throw Error('tri perm');if(!seen.has(j)){seen.add(j);O.push(j);}}
if(O.length!==1750)throw Error('not transitive');
const eig=[-10n,-7n,-5n,0n,2n,5n,10n,30n];
let W=A2.map((_,i)=>BigInt(i===0));
for(const l of eig)W=A2.map((R,i)=>R.reduce((s,j)=>s+W[j],-l*W[i]));
if(W.some(Boolean))throw Error('not annihilated');
const residues=eig.map(l=>{
 let v=A2.map((_,i)=>BigInt(i===0)),den=1n;
 for(const m of eig)if(l!==m){v=A2.map((R,i)=>R.reduce((s,j)=>s+v[j],-m*v[i]));den*=l-m;}
 if((1750n*v[0])%den)throw Error('nonintegral multiplicity');
 return Number(1750n*v[0]/den);
});
console.log({transitive:O.length,eig:eig.map(String),residues});

```
