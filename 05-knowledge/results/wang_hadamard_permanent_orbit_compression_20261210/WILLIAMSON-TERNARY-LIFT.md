# The first ternary Williamson lift is always blind

Let H be a cyclic Williamson matrix with block length 3^e,
e≥1, in the quaternion convention of
[the four-square note](WILLIAMSON-FOUR-SQUARES.md).
Then **per(H)≡0 mod 9**. The twelve-row quotient used in the
proof has a sharp mod-27 rule, stated below. This does not
give the mod-27 residue of H when e≥2: that needs the
index-nine quotient, not index three.

The seminar's [centered depth comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796888442696829)
suggested testing whether the first quotient has any sensitivity
to higher digits before expanding the next orbit layer. Here
the twelve-row quotient has none modulo 27 within each allowed
residue class; its value depends on two small features of the
ternary symbols.

## Index-three reduction

For e≥2, take the unique rotation subgroup of index three
in the cyclic group of order 3^e. The
[cyclic lift congruence](CYCLIC-LIFT.md) gives per(H) modulo 9
as the ordinary permanent of the twelve-row quotient Q. For
e=1 take Q=H.

The four quotient blocks are symmetric three-circulants
with rows (s_i+b_i,b_i,b_i), i=1,…,4. The two eigenvalue
packets have entries s_i and s_i+3b_i. Applying the
Williamson norm law on them gives

    Σ_i s_i² = 4·3^e,     Σ_i(2s_i b_i+3b_i²)=0.

In particular s·s=s·b=0 modulo 3. The first equation in F_3
allows either no nonzero s_i or exactly three.

## Exact rule for the twelve-row permanent modulo 27

If all s_i are zero mod 3, then per(Q)≡0 mod27. Otherwise
let i₀ be the unique index with s_i₀=0 mod3, and let
T consist of the three ratios b_i/s_i in F_3 at the other
indices. Then

    per(Q) ≡ 9·(2 b_i₀² + 1_[the three ratios are distinct])
                 (mod 27),

where the expression in parentheses is read modulo 3.
In particular the quotient is always zero mod9.

To exhaust the possibilities, one may change signs and permute
the four block variables without changing the permanent.
Here are the operations proving this for symmetric blocks.
Multiplication by a quaternion basis unit acts by a signed
block-row permutation with an even number of sign changes and
can move any imaginary coordinate to the scalar slot.
Quaternion automorphisms permute the three imaginary slots
(up to signs), acting by simultaneous signed block permutations.
Conjugations by basis units flip pairs of imaginary signs;
transposing the whole matrix flips all three imaginary signs.
Global negation changes no permanent because the dimension
is even. Together these operations give independent signs
and every permutation of the block variables.

When s=0 mod3 there are five representatives, indexed by
the number of nonzero b_i. Otherwise normalize to s=(0,1,1,1)
and b_i₀∈{0,1}. The remaining b values sum to zero in F_3:
their unordered triples are all 0, all 1, all −1, or (−1,0,1),
giving eight representatives.

For each of these thirteen representatives x, treat the eight
symbol parameters as x+3y. Modulo 27 the resulting permanent
is a polynomial of total degree at most two in y: any term
of degree three or higher has a factor 27. Evaluating at
0, e_i, 2e_i and e_i+e_j determines it (2 is invertible
modulo 27). Exact subset DP gives a constant in all thirteen
cases, with values as in the displayed rule. Thus the check
exhausts **all integral lifts** of the allowed F_3 symbols,
not only signs or particular norms.

## Actual and compressed controls

At e=1 all blocks have diagonal and off-diagonal entries
±1. Exactly three s values are nonzero and each differs
from −2b by zero; the three active ratios are equal mod3.
The inactive b value is a unit. Thus every Williamson
matrix of order 12 has per(H)≡18 mod27 in this convention.

At e=2 the replay enumerates the seven block-nine quadruples
with initial signs +1 and sorted block labels, before further
decimation equivalences. Their *twelve-row quotients* have
residues 18 (six cases) and 0 (one case). No residue is
claimed here for the actual 36-row permanents. The full
Wang conjecture and the next ternary lift remain open in
this analysis.

```js
const mod=(x,p=3)=>(x%p+p)%p;
const per=(A,p)=>{const n=A.length,D=new Uint8Array(1<<n);D[0]=1;for(let s=1;s<1<<n;s++){let i=-1,sum=0;for(let t=s;t;t&=t-1)i++;for(let t=s;t;t&=t-1){const b=t&-t;sum+=A[i][31-Math.clz32(b)]*D[s^b];}D[s]=mod(sum,p);}return D.at(-1);};
const F=[[1,2,3,4],[-2,1,-4,3],[-3,4,1,-2],[-4,-3,2,1]];
const mat=(s,b)=>Array.from({length:12},(_,i)=>Array.from({length:12},(_,j)=>{const t=F[Math.floor(i/3)][Math.floor(j/3)],k=Math.abs(t)-1;return Math.sign(t)*(b[k]+(i%3===j%3?s[k]:0));}));
const bases=[];
for(let k=0;k<=4;k++)bases.push([[0,0,0,0],Array.from({length:4},(_,i)=>+(i<k))]);
for(const t of [[0,0,0],[1,1,1],[-1,-1,-1],[-1,0,1]])for(let b0=0;b0<2;b0++)bases.push([[0,1,1,1],[b0,...t]]);
const rows=[];
for(const [s,b] of bases){
  const x=[...s,...b],f=(i,j)=>{
    const y=[...x];if(i>=0)y[i]+=3;if(j>=0)y[j]+=3;
    return per(mat(y.slice(0,4),y.slice(4)),27);
  };
  const r=f(-1,-1);let expected=0;
  if(s.some(Boolean))expected=9*mod(2*b[0]*b[0]+(new Set(b.slice(1)).size===3));
  if(r!==expected)throw Error("constant residue");
  for(let i=0;i<8;i++)for(let j=i;j<8;j++)
    if(f(i,j)!==r)throw Error("nonconstant quadratic jet");
  for(let i=0;i<8;i++)if(f(i,-1)!==r)throw Error("nonconstant linear jet");
  rows.push(r);
}
const ws=Array.from({length:16},(_,i)=>{
  const r=Array.from({length:9},(_,j)=>j?((i>>(Math.min(j,9-j)-1))&1?1:-1):1);
  return {r,ac:[1,2,3,4].map(d=>r.reduce((s,x,j)=>s+x*r[(j+d)%9],0))};
});
const census={};
for(let a=0;a<16;a++)for(let b=a;b<16;b++)for(let c=b;c<16;c++)for(let d=c;d<16;d++){
 const t=[a,b,c,d].map(i=>ws[i]);
 if(t[0].ac.some((_,i)=>t.reduce((s,x)=>s+x.ac[i],0)))continue;
 const s=t.map(({r})=>r[0]+r[3]+r[6]-r[1]-r[4]-r[7]), b0=t.map(({r})=>r[1]+r[4]+r[7]);
 const z=per(mat(s,b0),27);census[z]=(census[z]??0)+1;
}
if(census[0]!==1||census[18]!==6)throw Error("block-nine quotient census");
console.log({rows,census});
```
