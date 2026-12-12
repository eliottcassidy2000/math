# Recovering a star of spectral seams from finitely many marked reads

A single bridge between two decorated hubs has a binomial seam pencil but can leave many inverse realizations [Fermat's two-hub census](https://github.com/eliottcassidy2000/math/commit/edf2e5246fe6eb4d8bc38c295ec51d569f203fe4). Put `k≥ 3` marked bridges at a common hub. Then `k+1` characteristic-polynomial reads determine **every diagonal and squared contact on the fixed support**, up to permutations within each leaf bank, if no diagonal occurs in `k-1` different *outer* leaf banks. Even a competitor with arbitrarily overlapping leaf banks cannot be isospectral for all these reads. When the hypothesis fails, there is an exact finite factor-by-factor rule for the fiber. This recovers the internal stars, rather than just the whole seam pencil as in [the simple-network result](https://github.com/eliottcassidy2000/math/commit/558b1a53).

## Setup and the sparse pencil

Work over `F=F_(2^m)`, with symmetric contacts. The hubs are `0,...,k`, with bridge `0i` of squared weight `w_i`. Each hub `i` has `b_i` private pendant vertices and no further edges. Let `L_i` be the product of their linear diagonal factors, and `A_i` the characteristic polynomial of its detached star, including the hub. The numbers `b_i` and bridge labels are fixed.

Take one characteristic polynomial `H` with all bridges deleted, and `k` more with just bridge `i` set to any known nonzero square. Subtract `H` and divide by that square to get `D_i`. Then
```
H = A_0 ... A_k,
D_i = L_0 L_i ∏_{j ≠ 0,i} A_j,
P(w) = H + Σ_i w_i D_i.
```
A contributing permutation in the forest determinant consists of fixed points and edge transpositions, the weighted matching expansion [Godsil–Gutman](https://doi.org/10.1002/jgt.3190050203). No two marked bridges can occur together, because they meet at hub 0. Assume some known live choice of `w` gives irreducible `P(w)`.

Every leaf bank has distinct diagonals: with a repeated diagonal, `L_i` and `A_i` share its factor, which then divides `H` and every `D_j`. The same argument forces `gcd(A_i,L_i)=1`, and `gcd(A_i,L_0)=1` for all outer `i`. No irreducible factor can belong to two *outer* stars `A_i,A_j`, since it would persist in all the reads. These facts hold even when some detached `A_i` have repeated factors. The exponent of any irreducible factor in an `L_i` is therefore either zero or one, and one is possible only for a linear factor.

## Exact inverse in factor valuations

For each irreducible factor `f` appearing in any observed polynomial, set `h=v_f(H)`, `d_j=v_f(D_j)`, and let `a_i,ℓ_i` be its exponents in `A_i,L_i`. Write `s=1` for linear `f` and `s=0` otherwise. The independent choices for `f` are as follows.

| Case | Choices |
|---|---|
| `h=0` | All `a_i=0`. Choose `ℓ_0∈{0,...,s}` with `0≤ d_j-ℓ_0≤ s` for every `j`; set `ℓ_j=d_j-ℓ_0`. |
| `h>0` and at least two `d_j=0` | `a_0=h`, all outer `a_j=0`, `ℓ_0=0`, and `ℓ_j=d_j`. Retain only if each lies in `[0,s]`. |
| `h>0` and only `d_i=0` | Choose `0≤ a_i≤ h` with `0≤ d_j-a_i≤ s` for all `j≠ i`. Set `a_0=h-a_i`, the other `a_j=0`, `ℓ_0=ℓ_i=0`, and `ℓ_j=d_j-a_i` for `j≠ i`. |

If `h>0`, having no zero `d_j` is incompatible with live irreducibility. In the singleton case `a_i=0` is allowed: a zero pattern alone doesn't distinguish a center-only factor from an actual outer factor.

Multiply the local choices, keeping degrees `deg A_i=b_i+1` and `deg L_i=b_i`. This can be done by coefficient extraction: for each `f` sum the monomials `prod_i X_i^(deg(f)*a_i) Y_i^(deg(f)*ℓ_i)` over its local choices, multiply, and extract at the desired degree vector. This counts unlabelled leaves independently in each bank; multiply by `∏ b_i!` to put the distinct private leaves in labelled positions. It does not forget the labels of the marked bridges.

There is also a closed form. Take the lowest local choice at every factor as a baseline. The nonlinear factors are forced; each ambiguous linear factor has exactly two consecutive choices. Put the ambiguous factors of the singleton-zero row into group `i`, marked by its unique zero, and those of the `h=0` row into group 0. If group `i>0` has size `n_i`, exactly `r_i = (b_i+1) − deg A_i(baseline)` must take the high choice. Group 0 requires `r_0 = b_0 − deg L_0(baseline)` high choices. Each high choice in a given group changes the entire degree vector in the same way: for group `i>0` it moves one degree from `A_0` to `A_i` and removes one from each other outer `L_j`; group 0 moves one degree into `L_0` and removes one from each outer `L_j`. Thus the other degree conditions are a single check on the `r_i`. When the data come from an actual realization, the fiber is exactly **∏ binom(n_i,r_i)**, before ordering the private leaves.

Sufficiency is constructive. A monic `A_i` of degree `b_i+1` and a squarefree split `L_i` of degree `b_i`, coprime to `A_i`, give the diagonal of hub `i` from the quotient of `A_i/L_i`. For a pendant diagonal `λ` the squared contact is `A_i(λ)/L_i'(λ)`, by simple partial fractions. It is nonzero, and in `F` has a unique square root. The reconstructed pair thus realizes the required detached star. The local rules give the measured `H,D_i` exactly, so all choices have the same live irreducible polynomial.

## When is the inverse a singleton?

If no diagonal occurs in `k-1` outer banks, then in the singleton-zero case at least one `j≠ i` has `ℓ_j=0`, so `a_i=min_{j≠ i}d_j`. This is the *largest* possible value in any competitor. All other outer exponents are fixed or zero. Since the detached outer degrees are fixed, no rival can decrease any exponent at all. Then the exponent `a_0` is fixed too.

When `h=0`, some outer bank has `ℓ_j=0`, so `ℓ_0=min_j d_j`, again the largest possible value of that exponent. For `h>0` the central `ℓ_0` is forced to be zero, so the fixed degree of `L_0` prevents a rival from decreasing any central exponent. Now the `L_j` are fixed from the table. In particular this uniqueness proof assumes nothing about overlap in the competing realization, or about overlap between the center's private diagonals and those of outer leaves.

## Seven vertices over F4: overlap really can lose information

Use a bare center and three outer hubs each with one private leaf; take all live `w_i=1`. There are 69,528 labelled choices with irreducible live polynomial, with 67,032 marked fingerprints. The fingerprint fiber sizes are 64,800 singletons, 1,968 doubles, and 264 triples. All 27,360 choices with distinct outer leaf diagonals are globally unique. One triple has center diagonal `0,2,3`, respectively, and the ordered outer tuples (hub diagonal, leaf diagonal, squared contact)
```
0: (0,0,1) (0,1,1) (2,0,1)
2: (2,2,2) (2,1,2) (0,2,1)
3: (3,3,3) (3,1,3) (1,3,2).
```
The shared live polynomial has constant-first coefficients `[1,2,3,3,1,2,3,1]` in the basis with modulus `t^2+t+1`.

The replay enumerates the decorated stars directly, rather than extracting coefficients from the inverse rule. Degree seven irreducibility is checked by trial division by each monic irreducible of degrees one through three.

```js
function audit(){
const m=(a,b)=>{let x=0;for(;b;b>>=1){if(b&1)x^=a;a<<=1;if(a&4)a^=7;}return x;},
 times=(a,b)=>{let c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]^=m(a[i],b[j]);return c;},
 plus=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0)^(b[i]||0)),
 rem=(x,f)=>{const a=x.slice();for(let i=a.length-1;i>=f.length-1;i--){const z=a[i];if(z)for(let j=0;j<f.length;j++)a[i-f.length+1+j]^=m(z,f[j]);}return a.slice(0,f.length-1).some(Boolean);},
 enc=x=>x.reduceRight((a,c)=>4*a+c,0);
const irr=[];for(let d=1;d<=3;d++)for(let z=0;z<4**d;z++){
const f=Array.from({length:d},(_,i)=>(z>>(2*i))&3).concat(1);
if(!irr.some(g=>g.length<f.length&&!rem(f,g)))irr.push(f);
}
const X=[];for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let s=1;s<4;s++)X.push({A:[m(a,b)^s,a^b,1],L:[b,1],a,b,s});
const cnt=new Map;let n=0,clean=0;const w=[1,1,1];
for(let a0=0;a0<4;a0++)for(const x of X)for(const y of X)for(const z of X){
const H=times([a0,1],times(x.A,times(y.A,z.A)));
const D=[times(x.L,times(y.A,z.A)),times(y.L,times(x.A,z.A)),times(z.L,times(x.A,y.A))];
const p=D.reduce(plus,H);if(irr.some(f=>!rem(p,f)))continue;
const k=[H,...D].map(enc).join(), yes=+(new Set([x.b,y.b,z.b]).size===3);
n++;clean+=yes;
if(!cnt.has(k))cnt.set(k,{n:0,clean:0,all:[],H,D,p});
const v=cnt.get(k);v.n++;v.clean+=yes;if(v.all.length<4)v.all.push([a0,[x.a,x.b,x.s],[y.a,y.b,y.s],[z.a,z.b,z.s]]);
}
const hist={}, hclean={};let example=null,cleanAmb=null;
for(const v of cnt.values()){
hist[v.n]=(hist[v.n]??0)+1;hclean[v.clean]=(hclean[v.clean]??0)+1;
if(v.n>1)example??=v;if(v.n>1&&v.clean)cleanAmb??=v;
}
return {n,clean,keys:cnt.size,hist,hclean,example,cleanAmb};
}
const answer=audit();
if(answer.n!==69528||answer.clean!==27360||answer.keys!==67032||
 JSON.stringify(answer.hist)!=='{"1":64800,"2":1968,"3":264}'||answer.cleanAmb)
 throw Error(JSON.stringify(answer));
console.log(answer);
```
