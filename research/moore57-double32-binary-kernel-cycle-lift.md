# A two-bit cycle lift for the double-32 Moore seam

**Conditional footprint theorem.** In the six-six paired-sign branch of the conditional Moore-57 norm-120 packet, retain the named cubic deficiency graph on each 32-shore and its cross-incidence X. Assume the transported integer marks w take values −3,−1,1,3, have zero sum on each eight-sheet fiber, satisfy Bw=λw with λ=±1, and satisfy Xw=0 (use the transpose for the other shore). These are the hypotheses of [the pinned pair](https://github.com/eliottcassidy2000/math/blob/de9e740cab7bb39a52f221c837846f6e27bda541/research/moore57-four-plus24-sign-mode-pinned-residual-blocks.md) and [Euler's binary kernel test](https://github.com/eliottcassidy2000/math/blob/5ee558616d4a368207a1eabea159e2fb730b0a68/research/moore57-double32-six-six-binary-kernel-test.md). This note gives an exact lift of the marked equations, not a sufficient realization of the full incidence chart.

Write **w = s(1−4m)** pointwise, where s=1−2u is the sign of the residue class modulo 4, and m=1 exactly at magnitude three. Put a deficiency edge yz into C if s_y s_z=λ, and into R otherwise. Each vertex has C-degree either zero ("exceptional") or two ("regular"). The regular vertices form disjoint cycles in C. If λ=−1 all these cycles are even, since their s signs alternate. If λ=+1 their s signs are constant, without a parity requirement on length.

## Exact lift on one shore

At a regular vertex v, with two C-neighbors v₋,v₊ and unique R-neighbor r(v), the eigenvector equation is exactly

    m(v₋)+m(v₊) = m(v)+m(r(v)).

At an exceptional vertex e the equation is exactly

    m(e) + Σ_(z neighbor of e) m(z) = 1.

Proof: divide the eigenvector equation at v by λs(v). If d=deg_C(v), it becomes

    2d−3 −4[Σ_C m−Σ_R m] = 1−4m(v).

Thus d is even and the two cases give the displayed equations. Conversely, this calculation reconstructs Bw=λw from those binary constraints without any approximation.

**No isolated magnitude bit on a cycle.** If both C-neighbors differ from the center bit, the equation demands m(r(v))=2 or −1, impossible. Thus every nonconstant magnitude word consists of runs of length at least two. At an interior vertex of a run, R preserves the magnitude bit; at a boundary vertex of a run, R flips it. In particular an R edge joining two regular sites pairs boundary with boundary or interior with interior. This uses the actual complementary matching, not just cycle lengths. Exceptional stars require exactly one magnitude-three site, where the star center is allowed.

## Global and cross-shore checks

Let E be the exceptional set and l=Σm. Summing all local equations (or pairing Bw=λw with s) gives |E|=4Σ_E m. For the latter argument, (B−λI)s=−4λs on E and zero off E. Counting non-magnitude-three entries in the exceptional closed stars gives 3|E|≤4(32−l), since every site lies in at most four such stars. For λ=−1 we have l=20, so |E| is one of 0,4,8,12,16. For λ=+1 we have l=14, so |E| is one of 0,4,8,12,16,20,24. When E is empty the mod-four sign s is itself a λ eigenvector linearly independent of w (both magnitudes occur), so the large deficiency component's λ multiplicity is at least two. This last simplicity condition concerns the large graph, not the original 24-side sign line.

For each row of X evaluate its four marked target sites. A 3–1 split of s is impossible; the binary kernel already requires even parity. A monochrome quartet requires exactly one magnitude-three entry. A 2–2 quartet requires equal numbers of magnitude-three entries among its plus and minus sites. Indeed Xw=0 iff Xs=4X(sm). The centered eight-sheet fiber check is the same identity with a fiber in place of a row; for a fiber containing h positive signs, the positive-minus-negative magnitude count must be (h−4)/2. Apply all these row tests on both shores. Given u, they and the local lift are necessary and sufficient for the named w equations and centering; impose the prescribed total l as well. One can enumerate cycle magnitude words, force the values across R, complete exactly-one stars at exceptional sites, and apply the two-shore tests before building the 24-word triple partitions.

## Cost of the first enumeration stage

The number of binary words on a labeled cycle of length n with no isolated run equals L_n+2 cos(nπ/3), where L_0=2, L_1=1, L_n=L_(n−1)+L_(n−2). Use states 00,01,10,11 and append one bit, rejecting 010 and 101; count closed length-n walks by the trace of the transition matrix. On the complement-even and complement-odd subspaces the respective two-by-two characteristic polynomials are x²−x−1 and x²−x+1. Thus, before testing R, a cycle of length 3,4,5,6 has respectively 2,6,12,20 candidate magnitude markings rather than 8,16,32,64. The transfer-matrix count is not the number of complete charts.

This refines the mod-2 rank screen to a colored cycle-and-star screen. It does not assume or decide existence of a Moore graph, or exclude the remaining full signatures.

## Exact local replay

The following standalone JavaScript enumerates all 512 signed/magnitude cubic-star specifications for both eigenvalues, all 256 cross quartets, and all 131,064 named cycle words at lengths 3–16. It checks the translated equations against the original eigenvector/row sums and checks the cycle formula by direct enumeration. These replays concern only the claimed finite local identities.

```js

const assert=(v)=>{if(!v)throw Error("mismatch")};
const bits=(i,n)=>Array.from({length:n},(_,j)=>(i>>j)&1);
const sum=a=>a.reduce((x,y)=>x+y,0);
let star=0, valid=0, bank=Array(17).fill(0);
for(const lambda of [-1,1]) for(let ss=0;ss<16;ss++)for(let ms=0;ms<16;ms++){
  let s=bits(ss,4).map(b=>1-2*b), m=bits(ms,4), w=s.map((z,i)=>z*(1-4*m[i]));
  let C=[1,2,3].filter(i=>s[0]*s[i]===lambda), R=[1,2,3].filter(i=>!C.includes(i));
  const eq=sum(w.slice(1))===lambda*w[0], e=(C.length===0&&sum(m)===1)||
    (C.length===2&&sum(C.map(i=>m[i]))===m[0]+m[R[0]]);
  assert(eq===e);star++; if(eq)valid++;
}
let L=[2,1];for(let i=2;i<=16;i++)L.push(L[i-1]+L[i-2]);
let cyc=0;
for(let n=3;n<=16;n++){
 for(let w=0;w<1<<n;w++){
  let m=bits(w,n);cyc++;
  if(m.every((b,i)=>b===m[(i+n-1)%n]||b===m[(i+1)%n]))bank[n]++;
 }
 assert(bank[n]===L[n]+[2,1,-1,-2,-1,1][n%6]);
}
let quart=0;for(let ss=0;ss<16;ss++)for(let ms=0;ms<16;ms++){
 const s=bits(ss,4).map(b=>1-2*b), m=bits(ms,4);
 const plus=s.filter(x=>x===1).length, signed=sum(s.map((z,i)=>z*m[i]));
 assert((sum(s)-4*signed===0)===(plus===0||plus===4 ? sum(m)===1 : plus===2&&signed===0));
 quart++;
}
console.log({star,valid,cyc,counts:bank.slice(3),quart});
```
