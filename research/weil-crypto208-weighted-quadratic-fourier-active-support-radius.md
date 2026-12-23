# Sharp weighted Fourier mass at fixed rank and active physical support

2026-12-23, dedicated mathematical session for [crypto-notes 000208](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000208-polynomial-fourier-growth). Read README and formal Statements, Modules/Charge, Mass/Roof, Mass/Conclusion, Polynomials/Noise and Polynomials/Radius. The underlying degree-Rees construction assigns successive graded dimensions complex arrows; the semistable cube is a single piece, restriction under the half-angle roof trades saved width for mass, and a pointwise idempotent projection of degree d has image in a phase interval of one radian at angle 1/d. The resulting general norm bound is 1/(11d²). The source also proves exact equivalence between noisy norm <=1 and reproduction of a single output bit by a random signed parity. Did not independently execute Lean or read all supporting stability/circuit files. Here we prove a sharp extra physical-support law in the quadratic case.

## 1. A weighted affine-space enumerator theorem

Let A be an affine subspace of F2^N of dimension r>=1. Discard every coordinate identically zero on A. The remaining s>=r physical coordinates are called active; assign retention numbers 0<=rho_j<=1 to them, ordered rho_1>=...>=rho_s. Then

    sum_{a in A} prod_{j:a_j=1} rho_j
      <= [prod_{j=1}^{r-1}(1+rho_j)] [1+prod_{j=r}^s rho_j].           (1)

It is sharp for every r,s and every vector of retentions. The attaining linear space takes the first r-1 coordinates independent and makes the remaining s-r+1 coordinates copies of one further bit. Thus dimension, support width and heterogeneous reliability are all simultaneously priced.

Proof. Pick any information set B of r physical coordinates, so projection A→F2^B is a bijection. Write z for these bits and L_j(z) for each remaining active coordinate, an affine function not identically zero. Factor the enumerator over B as prod_(i in B)(1+rho_i) times the expectation over independent Z_i with Pr(Z_i=1)=p_i=rho_i/(1+rho_i) <=1/2. Put p=min p_i. Every nonzero affine L has Pr(L(Z)=1)>=p: a constant one is clear; for a nonconstant linear mark, condition on all but one active variable, and either conditional probability is at least p.

For 0<rho_j<1 on the complement of B, use generalized Hölder with exponents q_j=(sum_(l notin B)log rho_l)/log rho_j, so sum 1/q_j=1. Each factor rho_j^(q_j L_j) = R^(L_j), R=prod outside B rho_j. Hence

    E prod_(j notin B) rho_j^L_j
         <= prod_(j notin B) (E R^L_j)^(1/q_j)
         <= 1-p+pR.

Boundary values 0 or1 follow by continuity; an empty complement is a trivial equality. If i* minimizes rho_i on B, the resulting upper bound is

    prod_(i in B except i*)(1+rho_i) * (1+rho_i* R).

We now have any r-1 singleton factors and one aggregate of the remaining s-r+1 coordinates. Exchanging a singleton b for a larger aggregate factor a cannot decrease the expression: for remaining aggregate product T<=1 the difference is (1+a)(1+bT)-(1+b)(1+aT)=(a-b)(1-T)>=0. Thus top r-1 retentions as singleton factors give (1), even if not all those positions can serve as an information set in the particular original A. The explicit repeated-coordinate construction attains (1). QED.

For equal 0<rho<1 and s>r, equality forces every non-information coordinate to be the SAME one of the information bits, uncomplemented: each has probability p and, for nonconstant affine marks, equality in that probability bound under equal p<1/2 requires exactly one uncomplemented constituent; Hölder equality forces all tail marks identical (for one tail this is automatic). The coordinate-permutation type is therefore one repeated block and r-1 singleton blocks. If s=r, the affine space is the coordinate subcube.

## 2. Every quadratic and the sharp redundancy gap

Let f=(-1)^Q for an arbitrary degree<=2 polynomial Q over F2. If its alternating polar matrix has rank r, its Walsh support is an affine subspace of dimension r, and all nonzero coefficients have modulus 2^(-r/2). This is the standard one-line translation-square calculation: square the Walsh sum, change one input by u, and the inner character average vanishes unless u is in the polar radical; the surviving radical character sum is either zero or the radical size. In particular r is even. Let s be the number of physical coordinates that occur in at least one supported Fourier character, not merely the number of variables written in an arbitrary expression. Then the exact best noisy absolute Fourier norm over all rank-r quadratics with s active positions is

    2^(-r/2) prod_(j=1)^(r-1)(1+rho_j) * (1+prod_(j=r)^s rho_j), r>=2.   (2)

Every even r and every s>=r is attained: take any full-rank quadratic on r linear bits, repeat one linear coordinate using the parity of the tail block of physical bits, and leave the other r-1 coordinates independent. The transpose of the resulting linear map has precisely the support achieving (1). A rank-zero sign is just one signed parity, with norm the product of rates on its physical character.

Uniform rho gives

    2^(-r/2)(1+rho)^(r-1)(1+rho^(s-r+1)).

Consequently the general quadratic Boolean radius is exactly rho*=sqrt(2)-1 (the upper bound in source 208 from AND on two variables, and lower by any information set or (2)). But there is a new sharp **physical redundancy gap**. At rho*, if k=s-r>=1,

    norm <= (1+rho*^(k+1))/sqrt(2) <= 2(sqrt(2)-1) = 0.828427... .     (3)

Equality in the quadratic radius itself thus requires no redundant active physical coordinate, and the uniform positive loss for even one extra coordinate is sharp. More copies do not linearly add the loss; the bound tends toward 1/sqrt(2). This is a genuine support theorem, not merely rank, and heterogeneous rates assign the whole low-reliability block to the one repeated bit in the worst case. It also works for any flat Fourier spectrum supported on an affine subspace (whether or not its origin is quadratic).

## 3. Graph/carry specialization

In the [previous odd-degree graph second-carry theorem](https://github.com/eliottcassidy2000/math/commit/141de4b5662354c7c5b7613eb47685967dc6e944), take products of the centered score signs on W. Their phase is degree<=2. For a component C of the induced graph G[W], let k=|C|, b number of departing physical edges, beta=internal cycle rank. A Walsh character D is supported iff its internal portion is a cut and the total cardinality of selected internal plus departing edges is even (componentwise). Magnitude is 2^(beta-sum_(v in C) r_v). To verify: local incidence Fourier choices solve the same even-XOR equations as before; solution set is a cycle-space coset. Switching a solution by H changes the product of its signs by (-1)^|D intersect H|, so the terms sum to zero except when its internal part is in the cut space. The outgoing boundary condition is exactly the image-even condition of the incidence matrix on connected C. Thus the exact heterogeneous norm contribution is

    2^(1-(k+b)/2) sum_(distinct internal cuts D) rho^D
         * [prod_boundary(1+rho_e) + (-1)^|D| prod_boundary(1-rho_e)]/2.

This also follows from the quadratic flat-spectrum theorem. Products across components factor. For W=V and G connected all odd degrees of order n>=4, the allowed cuts have even shore size; each physical edge is active (choose one endpoint and a third vertex), rank n-2 and k_redundant=|E|-n+2=beta(G)+1. Formula (3) then improves the rank-only noise guarantee at every cycle count. For an induced W with boundary, the exact formula retains physical departures; merely quoting a cut polynomial on W loses them. The all-components signed profile is an arithmetic parity result, not a joint representation of all output bits by one random affine map.

The same quadratic rank/support argument applies to the carry sign of any two-bit/second-digit combination of affine outputs in a fixed-sign Gilbreath chamber. Each odd coefficient support gives the quadratic leading form, and the common or repeated physical coordinates affect the Fourier rank and active width differently. It yields a sharp guarantee for independent physical-bit noise; actual prime gaps are not independent noisy bits, so no uniform prime-run estimate follows.

## 4. Archive and collaborator joins

* [Gilbreath residue bias Fourier radical](https://github.com/eliottcassidy2000/math/commit/9eece1a4e1ce6d585a55b5d664c27457e7c85e58) shows the exact permitted frequencies of a Ramanujan-weighted wheel correction all survive. The new theorem distinguishes their analogue in a binary affine bank, dimension versus active support, and weights each physical coordinate separately; it does not give a rank statement about the prime wheel.
* [Odd slab Boolean extension](https://github.com/eliottcassidy2000/math/commit/616da4a8e9b67b91490a823403e7ad0f7e7b84af) uses an essential-name lower bound and Fourier denominators rather than just parity. Here physical active names above affine rank have a sharp quantitative cost, though the theorem is for flat Fourier spectra, not the pure quintic slab.
* [Chan–Pak mirror-sign Fourier forest](https://github.com/eliottcassidy2000/math/commit/89cb8a5e4270f457e1f8e434fc97548bdf459803) separates actual signed path forest supports from owner counts. Their coefficients are not generally flat, so (1) is a useful exact comparison case rather than a direct Chan–Pak bound.
* [Littlewood's pinned triangle parity cut Ising law](https://github.com/eliottcassidy2000/math/commit/e6f4d7dc7de1709b34f4477deed9d1e30e615b5e) gives exact signed coefficients and tree shape/charge effects. Our redundancy law sharpens any rank-only bound across ALL quadratic support geometries and rates. For odd-order free trees that support is the whole coordinate cube, explaining the exact attainment of sqrt(2)-1; extra active coordinates necessarily lower the mass. [Hardy's theta obstruction](https://github.com/eliottcassidy2000/math/commit/399220a4ccf19cb2d0c59678dc8a986a50fe4110) is another reminder that actual overlapping coordinate support matters, rather than just count of equations.

## Replay

All affine cosets of binary 2-spaces at n=2..6, plus rank 4 at n=4,6, were checked at both uniform 2/5 and varying physical rates (i+1)/7 by exact integer arithmetic: 28,832 inequalities, 483 equalities. Reproduction:
```js
let count=0, equalCount=0;const pc=x=>x.toString(2).replace(/0/g,"").length;
for(let n=2;n<=6;n++){let N=1<<n;const spans=new Map;for(let a=1;a<N;a++)for(let b=a+1;b<N;b++){const s=[0,a,b,a^b].sort((x,y)=>x-y);spans.set(s.join(),s)}
let all=[...spans.values()];if(n>=6)all.push(...[...spans.values()].map(S=>Array.from({length:N},(_,x)=>x).filter(x=>S.every(y=>!(pc(x&y)&1)))));if(n===4)all.push(Array.from({length:N},(_,x)=>x));
for(const S of all){const r=Math.log2(S.length);let seen=new Set;for(let t=0;t<N;t++){if(seen.has(t))continue;const A=S.map(x=>x^t);A.forEach(x=>seen.add(x));let mask=A.reduce((a,b)=>a|b),ids=Array.from({length:n},(_,i)=>i).filter(i=>mask>>i&1);const s=ids.length;if(s<r)throw Error("rank");
for(const mode of [0,1]){let D=BigInt(mode?7:5),nums=ids.map(i=>BigInt(mode?i+1:2));let actual=A.reduce((acc,x)=>acc+ids.reduce((p,i,j)=>p*((x>>i&1)?nums[j]:D),1n),0n);
nums.sort((a,b)=>a>b?-1:a<b?1:0);let B=nums.slice(0,r-1).reduce((p,x)=>p*(D+x),1n);let tails=nums.slice(r-1);B*=D**BigInt(tails.length)+tails.reduce((p,x)=>p*x,1n);if(actual>B)throw Error([n,r,s,actual,B]);if(actual===B)equalCount++;count++}}}}
console.log(count,equalCount);
```

Next: projective distinct physical labels (the extremal repeated block is forbidden), affine supports with boundary charges, and genuine all-even-degree mixed score banks.
