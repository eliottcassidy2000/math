# Marked eleven-cell bridge: Collatz cover, ternary Golay, and primitive triples

Dec. 12, 2026. Joint session with the golden-11 workstream. **PROVED finite dictionary and exact checks.** Inherit the Fibonacci torus and its cover from [THM-4592](../../01-canon/theorems/THM-4592-the-eleven-squares-fibonacci-torus-is-the-period-five-collatz-cycle-set.md), and the syndrome/Frobenius model from [golden signed relation geometry](golden_signed_relation_geometry_20261019.md) and [the signed budget lift](gold_budget_golden_golay_20261019.md). The additional coordinates here are a Paley head/tail mark and a second cover panel. The attached [arXiv:2506.24088v2](https://arxiv.org/abs/2506.24088v2) is Brittenham–Hermiller on unknotting number, not the eleven-squares source; THM-4592 identifies Pingyou Ltd., *The Fibonacci Geometry of Eleven Squares*, as that source.

## One named map on all 243 syndromes

Let κ use the unaccelerated Collatz clock C of THM-4592. Its period-five carrier is F_11 (fixed 0, the −5 and 1/13 cycles), and the 121-cell cover has coordinates (α,β) where C acts by (4α,8β). Its fifth power is the deck flip β↦−β. Write H for the nonzero squares mod 11, χ for the quadratic character, and orient the Paley arcs by i→j iff χ(j−i)=+1. Let G_5=F_11⋊H act on the cover by (α,β)↦(aα+b,aβ).

Use two panels ε∈{±1}, one for each sign, plus a distinguished zero. Map the latter to the zero ternary error. If β=0, map (ε,α,0) to the single error ε at α. Otherwise orient the unordered support {α−β,α+β} as i→j in the Paley tournament, put ε at i, and put εχ(2β) at j. For each unordered pair the midpoint α is unique and the two choices of β give opposite χ, since −1 is nonsquare. Thus the formula gives all four error sign choices exactly once. It is G_5-equivariant: translation preserves the difference, and a square dilation preserves the oriented tail and χ. Under the inherited syndrome model S(e)=Σ e_i ζ^i, a↔3^k acts on the result as t↦ζ^b t^(3^k).

This is a concrete bijection from the marked cover to all 243 syndromes, not merely a count. The C^5 deck flip changes only the error sign at the Paley head, and fixes singles and zero. It is not the old decoder's coordinate reflection. In fact the transported C on the syndrome set has permutation type 1^3 5^4 10^22: on β=0 each panel has one fixed point and two 5-cycles, all 110 off-axis cells per panel have period 10, and the distinguished zero is fixed. Hence its fifth power has 23 fixed points, not a power of 3. No conjugacy by any permutation can turn it into a linear F_3 operator, or an affine one with a fixed point. The G_5 action does linearize; that does not linearize the Collatz clock on the cover.

## What 2, 3, 11, 7 and 21 actually share

The [prime square-bracket result](decoder_prime_square_20260925.md) is about a **nontrivial** multiple staying in ((2m−1)^2,(2m+1)^2], not just p lying below the next square. For m≥3 even twice the smallest integer in the bracket lies above the top; the first two brackets give exactly the primes 2,3,11. Taking the upper endpoint strict does not change the prime list.

For any m≥2 the primitive triple
```
 (2m−1, 4·binom(m,2), 4·binom(m,2)+1)
```
comes from Euclid's neighboring parameters m,m−1. Its even leg is exactly the count of signed ternary errors with weight two on m coordinates. For 2·3+1=7 use m=4 and get (7,24,25); for 2·11−1=21 use m=11 and get (21,220,221). In the latter case the 220 errors split into four regular 55-element G_5 orbits, indexed by the two Paley-oriented signs. Adding zero and the 22 singles gives 243=1+2·11². The odd legs are the archived [Chan–Pak Hamilton-count gaps](../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md), whose reason is the strong-tournament floor and multiplicative component rule; this count identity does not preserve Hamilton-path counts.

## The 223/233 merge yields a marked commutative square mod 11

Use the distinct accelerated Terras convention T: the odd branch is (3x+1)/2, and the even branch is x/2. Then T(223)=335 and T^9(233)=334. At the last merge the two six-step runs are
```
334 → 167 → 251 → 377 → 566 → 283 → 425
335 → 503 → 755 → 1133 → 1700 → 850 → 425.
```
Each word has four odd steps; starting numbers shifted by 64k retain their first six parity choices. Therefore both outputs become 425+81k, since the linear coefficient over the six steps is 81/64. Modulo 11, the induced maps on the two **parity cylinders** are respectively f_L(x)=9x+4 and f_R(x)=9x+6; f_R(x+1)=f_L(x). Both are in G_5, and all residues occur along each cylinder because 64 is a unit modulo 11. This refines the [THM-4581 relation-group bridge](../../01-canon/theorems/THM-4581-haar-coalescence-affinely-related-collatz-orbits-merge-almost-surely.md) for the named pair. There is no globally defined Collatz branch modulo 11 without the parity sidecar.

## Exact replay

Take ζ represented by X in F_3[X]/(X^5+2X^3+X²+2X+2). The replay checks ζ^11=1; the polynomial is coprime to X−1, and each nontrivial root of X^11−1 has degree ord_11(3)=5, so this quotient is a field. It verifies both syndrome enumerations and the merge over all eleven residue labels.
```js
const mod=(s,p)=>(s%p+p)%p;
const red=[2,2,1,2,0];
const p=[[1,0,0,0,0]];for(let i=0;i<11;i++){const a=p.at(-1);p.push([0,...a.slice(0,4)].map((v,j)=>mod(v-a[4]*red[j],3)));}
if(p[11].join()!==p[0].join())throw Error("order");
const S=(i,a,j,b)=>p[i].map((v,k)=>mod(a*v+b*p[j][k],3)).join("");
const field=new Set(["00000"]);for(let i=0;i<11;i++)for(const a of [1,2]){
 field.add(S(i,a,0,0));for(let j=i+1;j<11;j++)for(const b of [1,2])field.add(S(i,a,j,b));}
const qr=new Set([1,3,4,5,9]),cells=new Set(["00000"]);
for(const e of [1,2])for(let u=0;u<11;u++)for(let v=0;v<11;v++){
 if(!v){cells.add(S(u,e,0,0));continue;}
 const a=mod(u-v,11),b=mod(u+v,11),sign=qr.has(mod(2*v,11))?1:2;
 cells.add(sign===1?S(a,e,b,sign*e):S(b,e,a,sign*e));
}
if(field.size!==243||cells.size!==243)throw Error("syndrome collision");
const step=x=>x%2?(3*x+1)/2:x/2;
for(let k=0;k<11;k++)for(const x of [334+64*k,335+64*k]){
 let y=x;for(let j=0;j<6;j++)y=step(y);
 if(y!==425+81*k||mod(y,11)!==mod(9*x+(x%2?6:4),11))throw Error("merge");
}
console.log(field.size,cells.size);
```
