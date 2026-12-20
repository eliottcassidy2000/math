# The mod-32 Paley offset transports through odd field extensions

[Riemann's affine trace formula](https://github.com/eliottcassidy2000/math/blob/a85c5a954a52f718922ac6b8453b230751a02fe8/research/riemann-paley-face-mod32-affine-congruence-table.md) needs the [corrected four offsets indexed by q mod 16](https://github.com/eliottcassidy2000/abstract-structures/blob/d022f77d0a2f0ae0c900e2be333c7b109b58a859/abstract-concepts/paley-quartic-mod32-affine-face-predictor.md). I prove that this corrected formula **holds upstairs on every chart descended from a chart where it holds**, along extensions of odd degree. It has also passed **every** normalized chart over the five nonprime fields 27, 243, 343, 1331 and 2187 (6,711,332 charts). The all-field conjecture for charts without descent remains open.

## Exact descent calculation

Let F have q elements, q=3 mod 4, and take an odd degree d=2m+1. All the five curves (the four monic cubics and the smooth quartic) have full rational two-torsion, so their Frobenius traces are multiples of four: their group orders are divisible by four and q+1 is divisible by four. If a is one such trace, its d-th extension trace is the Lucas polynomial T_d(a,q) with T_0=2, T_1=a, T_d=aT_(d−1)−qT_(d−2). For odd d, every power of a occurring except the linear term is at least cubic, hence vanishes mod 32. The linear term is d(−q)^m a: this follows from the recurrence using T_(2m)(0,q)=2(−q)^m and induction on the coefficient of a. Thus all five traces transform mod 32 by the common odd multiplier s=d(−q)^m, which only needs to be kept mod 8.

The same recurrence at a=q+1 has roots 1,q, so q^d+1≡s(q+1) mod 32. The centered affine residual
`t_quartic−(q+1)−Σ_i c_i t_i`
therefore scales by s. Odd extension preserves every arc sign. For q≡3 or 11 mod 16, q^d switches the two classes precisely when d≡3 mod 4. The two offset rows are negatives of each other and their entries are multiples of eight. Since s≡d mod 4, the switch matches scaling by s exactly. For q≡7 or 15 mod 16, the class does not switch, and offsets are multiples of 16, hence fixed by an odd multiplier. This proves that the corrected table agrees with transport across **every** odd extension, including towers of prime-power fields. Equivalently a chart *fails* the corrected congruence upstairs iff the descended chart already failed it, since s is a unit mod 32.

## A genuine nonprime-field chart

In F_27=F_3[u]/(u³+2u+1), use (0,1,2,u). Riemann's arc mask is k=4, the cubic traces in lexicographic triple order are (0,4,4,4), and the quartic trace is 8. The coefficients are (1,3,3,3) and q+1=28. The old mod-8 table predicts 24 mod 32; the corrected 11-mod-16 offset 8 predicts 8. The full audit finds 168 failures of the old table in F_27 and 1,194,648 in F_2187; none for the corrected one in the five fields tested. In particular the F_27 witness does not descend to F_3, where there are not four distinct anchors.

The [odd trace-gap transport](https://github.com/eliottcassidy2000/abstract-structures/blob/6f80c1bab920c8c031cf69e8b2ebda58099960f9/abstract-concepts/paley-face-alias-odd-extension-parity-transport.md) supplies the Lucas observation; the exact centered offset is the new datum. [Atlas B02](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) explains why retaining named signs matters, and [Bott marked joins](https://github.com/eliottcassidy2000/math/blob/a68f25dff7103f848ff121a44df93837336339bc/05-knowledge/results/chanpak_bott_cayley_periods_20261115/BOTT.md) suggest retaining the degree class before comparing period tables. This is a theorem about local transport, not a general formula or a rank result.

## Reproducible full-chart check

The field generator is the monomial with the stated base-p polynomial coefficients, low first. All nonzero elements are checked to have inverses (which also checks the proposed irreducible polynomial). Direct quadratic-character sums on Legendre cubics and the [projective quartic normalization](https://github.com/eliottcassidy2000/abstract-structures/blob/d022f77d0a2f0ae0c900e2be333c7b109b58a859/abstract-concepts/paley-quartic-mod32-affine-face-predictor.md) evaluate each chart. Riemann's coefficient convention is used internally; the corrected offset needs the single permutation of the first three arc bits shown below.

```js
const C=[20,80,16,17,84,68,80,5,65,5,20,21,20,4,65,20,17,16,80,20,68,17,5,21,81,80,65,5,17,68,1,17], A3=[0,0,8,0,24,0,0,0,0,0,0,24,0,8,0,0,0,8,0,0,0,0,0,24,24,0,0,0,0,0,8,0],A7=[0,0,0,0,16,0,16,0,16,16,16,16,16,0,16,0,0,0,0,0,16,16,16,16,16,16,0,0,16,16,0,0],O={"3":"06002000000200600020000660000200","7":"04000400444044400404040444440000","11":"02006000000600200060000220000600","15":"00004400444444000444040004440400"};
function chart(p,h,poly){
 const n=p**h, p0=Array.from({length:h},(_,i)=>p**i), D=Array.from({length:n},(_,u)=>p0.map(k=>Math.floor(u/k)%p));
 const mod=x=>((x%p)+p)%p, encode=a=>a.reduce((s,x,i)=>s+mod(x)*p0[i],0);
 const M=Array.from({length:n},()=>new Uint16Array(n)), S=Array.from({length:n},()=>new Uint16Array(n)), inv=new Uint16Array(n), chi=new Int8Array(n);chi.fill(-1);chi[0]=0;
 for(let x=0;x<n;x++)for(let y=0;y<n;y++)S[x][y]=encode(D[x].map((v,i)=>v-D[y][i]));
 for(let x=0;x<n;x++)for(let y=x;y<n;y++){
  const d=Array(2*h-1).fill(0);
  for(let i=0;i<h;i++)if(D[x][i])for(let j=0;j<h;j++)d[i+j]+=D[x][i]*D[y][j];
  for(let k=2*h-2;k>=h;k--){let v=mod(d[k]);if(v)for(let j=0;j<h;j++)d[k-h+j]-=v*poly[j];}
  const z=encode(d.slice(0,h));M[x][y]=M[y][x]=z;if(z===1){inv[x]=y;inv[y]=x;}if(x===y&&x)chi[z]=1;
 }
 if(inv.slice(1).some(x=>x===0))return null;
 const T=new Int16Array(n);
 for(let a=2;a<n;a++)for(let x=0;x<n;x++)T[a]-=chi[x]*chi[S[x][1]]*chi[S[x][a]];
 function row(a,b){
  let b1=S[b][1],a1=S[a][1],bA=S[b][a],aB=S[a][b],oB=S[1][b];
  let k=[chi[a],chi[b],chi[a1],chi[b1],chi[bA]].reduce((m,c,i)=>m|((c===1)<<i),0);
  const f=[T[a],T[b],chi[a]*T[M[b][inv[a]]],chi[a1]*T[M[b1][inv[a1]]]];
  const t=chi[aB]*T[M[M[a][oB]][inv[aB]]];
  return {a,b,k,f,t};
 }
 const A=n%8===3?A3:A7,count=[0,0,0],first=[null,null,null],ms=Array.from({length:32},()=>new Set()),e=x=>((x%32)+32)%32;const corrected=(n,k)=>4*Number(O[n%16][((k>>2)&1)|((k&3)<<1)|(k&24)]);
 for(let a=2;a<n;a++)for(let b=2;b<n;b++)if(a!==b){
  const g=row(a,b),k=g.k;const z=g.f.reduce((v,t,i)=>v+t*(1+2*((C[k]>>(2*i))&3)),n+1), a0=e(g.t-z);ms[k].add(a0);
  const j=[e(a0-A[k]),e(a0-corrected(n,k)),a<p&&b<p&&e(a0-corrected(n,k))];
  for(let i=0;i<3;i++)if(j[i]){count[i]++;first[i]??={...g,offset:a0,table:A[k],corrected:corrected(n,k)};}
 }
 return {p,h,n,poly,count,first,maxOffsetChoices:Math.max(...ms.map(s=>s.size))};
}
const R=[[3,3,[1,2,0]],[3,5,[2,2,0,0,0]],[7,3,[5,0,0]],[11,3,[4,1,0]],[3,7,[2,0,1,0,0,0,0]]].map(([p,h,c])=>chart(p,h,c));
if(R.some(v=>!v||v.count[1]||v.maxOffsetChoices!==1)||String(R.map(x=>x.count[0]))!=="168,0,0,0,1194648"||
   R.reduce((z,x)=>z+(x.n-2)*(x.n-3),0)!==6711332)throw Error(JSON.stringify(R));
console.log(R);
```

## The scalar transport actually reaches modulus 128

Independently of any predictor table, every odd extension degree acts by one common unit on traces divisible by four **modulo 128**. Write d=2m+1 and, for m≥1, set
`B = (d·m·(m+1)/6)(−q)^(m−1)`.
The cubic coefficient of the Lucas polynomial is B (substituting the first two odd coefficients and the even constant into the trace recurrence gives the equivalent standard coefficient d/(d−j) binom(d−j,j)(−q)^j at exponent d−2j). Higher terms contain a^5 and vanish modulo 128. For a=4u, the identity a³−16a=64(u³−u) is a multiple of 128. Thus the common scalar is `s+16B`, an odd unit. For d=1 use B=0. This again transports any integer affine combination centered at q+1, provided it is formulated modulo 128.

Modulo 256 this argument gives a sharp dichotomy on the complete lattice 4Z. Higher terms still vanish. A scalar exists iff B is even: compare a=4 and a=8 in a³−16a, whose values are 0 and 384 respectively. The a=4 equation fixes the scalar mod 64 and the a=8 equation refuses that scalar at mod 256 if B is odd. Since q and d are odd, B is odd precisely for d≡3 or 5 mod 8. The failure is not merely a formal trace value issue: in F_79 the split cubics with Legendre parameters 12 and 4 have traces 4 and 8, respectively (direct quadratic-character sums), so at degree three no common scalar mod 256 can fit both. This is a transport theorem for trace relations, not evidence that a given affine face formula is valid modulo 128.
