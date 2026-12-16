# Four-channel capacity drops from eleven to ten at the third dyadic digit

Extend [Neményi's small channel widths](https://github.com/eliottcassidy2000/math/blob/1ed4948af4efc7b6bf7cb6fdb093b674efc5f637/research/rh-witt-exact-crt-channel-gluing-and-small-widths.md) and the [intrinsic Fano explanation](https://github.com/eliottcassidy2000/math/blob/675654227885489bc806ceb3e87009fe51fbd695/research/rh-witt-fano-pair-channel-characteristic-two-intrinsic.md) by looking at width four in the pair-visible degree band. Let K=UV with four channels, a unit at each diagonal, and K_ij K_ji=0 off diagonal. Normalize each diagonal to one by scaling its column if desired. The largest possible bank has **11 taps modulo 2 and modulo 4, but only 10 modulo 8 and every higher dyadic precision**. The first jump at width three instead occurs from modulus 2 to modulus 4.

## Exact binary census

Over F₂ each tap is a pointed flag (row u, column v) in F₂⁴ with u·v=1. There are 120 possible flags. Two flags are compatible if at least one reciprocal evaluation is zero. A bank is a clique in this flag graph. GL(4,2) acts transitively on the flags, so fix the flag (0001,0001). Then branch on the remaining compatible flags, discarding a branch when its size plus the number of remaining candidates is less than eleven. The [standalone replay](https://github.com/eliottcassidy2000/math/blob/e0f06375bcf55354c9a2b771e7aa7acf2e633ee4/research/rh-witt-eleven-taps-width-four-replay.mjs) finds 616 anchored size-eleven banks, no size-twelve bank, and hence 6720 size-eleven banks globally. Using coordinate transvections gives precisely two orbits, each of size 3360, exchanged by transpose. (An unordered bank is used in these counts.)


Euler’s [labeled census for exact-one-zero supports](https://github.com/eliottcassidy2000/math/blob/f15fd4ca8fc936e7e5377457246ffe778ac5ad37/research/rh-witt-extremal-binary-charts-exact-census.md) counts different objects. Here the two unordered GL orbits give two simultaneous-relabeling classes of binary matrices. Every factorization of a rank-four matrix is unique up to GL(4,2), since its row and column factors both have full rank. Consequently the labeled count here is 6720·11!/20160 = 11!/3 = 13,305,600, with 11!/6 from each of the transpose classes. Each class has a six-element stabilizer by orbit-stabilizer. The double-zero pairs are indispensable; Hadamard’s [exact-one-zero theorem](https://github.com/eliottcassidy2000/each-problem/blob/9be5f1347890613b17cb1af594a46729568841c3/rh/exact-one-zero-binary-tap-capacity-arf-four-clock.md) caps the fully oriented width-four banks at eight.

## A pair hidden through modulus four

Any lift of the binary matrix has the form K=A+2E mod 4. If A_ij=0 and A_ji=1, then E_ij=0. If both are zero, both lifts are allowed by reciprocal vanishing mod 4. An invertible 4 by 4 pivot exists after binary reduction. The vanishing Schur complement is equivalent to factoring through four channels. As 2²=0 in Z/4, the Schur-complement equations on E are affine over F₂: their linear part, after division by 2, is LER, where L and R are the binary left and right eliminators of the pivot. Explicitly after putting the pivot first, L=(−A_BL P^(-1), I) and R=(−P^(-1) A_TR,I)^T.

In either orbit there are four pairs for which A_ij=A_ji=0. The affine equations force both lifted entries of one pair to be 2 mod 4, and the other six entries to be 0 mod 4. For the representative with flags (as integer masks)
(1,1),(2,2),(4,7),(5,14),(6,13),(8,15),(9,10),(10,9),(12,11),(13,6),(14,5),
the forced pair is the first two taps. The replay tests all eight-bit local reports by adding those eight coordinates as linear constraints, so this is a statement about *every* lift, not one selected lift. Thus modulo 8 the forced pair has product 4, never zero. Nothing about fixed values of the other entries at the third bit is needed.

A factorization attaining eleven modulo 4 is the following, reducing the entries of UV modulo 4:
```
U=[[1,2,3,0],[2,1,3,3],[0,0,1,1],[1,0,0,3],[0,1,0,0],[0,0,0,3],[3,0,1,1],[0,3,1,0],[0,0,1,0],[1,0,0,0],[0,1,0,1]]
V=[[1,0,0,0,1,1,1,0,0,1,0],[0,1,0,0,3,0,3,0,1,0,1],[0,0,1,0,0,0,3,3,1,1,1],[0,0,0,1,1,1,1,1,3,0,0]]
```
For ten taps at every precision use the integral signed-Pascal rank-four chart with its unit triangular pivot, as in [Friesen, Hamed, Lee and Theis, §5](https://arxiv.org/abs/1208.2920) and the [pair-band construction](https://github.com/eliottcassidy2000/math/blob/9b5bfc58b6e823bcb3542d27bdd5742c68051676/research/rh-witt-sharp-layered-carrier-for-pair-visible-band.md). Reduction to modulus 8 prohibits eleven at higher precision. This concerns the central channel factorization with unit marks, not the unrestricted number of unweighted vertices or the prime-side inequality.

Archive draws: [signed Smith wheel and magic-square seams](https://github.com/eliottcassidy2000/math/commit/7011e583b3f48a22ada4af6f119c8a577be2f24b), [finite planar Jacobian octuple audit](https://github.com/eliottcassidy2000/math/commit/c2ef99797a6d74aa093fc01c6fb1cf8c752e9fc9), and [sevensphere orientation audit](https://github.com/eliottcassidy2000/math/commit/890752e74c0ae21a4eb0116fc83eb53312957020).

## The entire higher-digit failure can be localized to one pair

Following [Lagrange's width-three localization](https://github.com/eliottcassidy2000/math/blob/20bfe58eae30fb5e2f89ceb3e87009fe51f79e4dada4d7a/research/rh-witt-fano-lift-single-pair-localization-and-odd-syndromes.md), the eleven-tap width-four failure is sharp even as an integer construction. The matrix below has a determinant-one four-by-four pivot. All 49 bordered five-by-five minors vanish, so its factorization through four channels is integral. The only nonzero reciprocal product is 4 at the named first pair. Rescale diagonal signs and relabel to put that single failure at any prescribed pair, including the pair of latest degrees. It has valuation two, so every other pair passes at every dyadic precision. This does not promise any triple reads.

```js
const B=[[1,2,-1,0,-1,1,0,1,1,0,1],[2,1,-1,-1,0,1,1,0,1,1,0],[0,0,1,1,1,1,0,0,0,1,1],[1,0,0,-1,0,0,0,-1,1,1,0],[0,1,0,0,-1,0,-1,0,1,0,1],[0,0,0,-1,-1,-1,-1,-1,1,0,0],[-1,0,1,1,0,0,-1,0,0,0,1],[0,-1,1,0,1,0,0,-1,0,1,0],[0,0,1,0,0,0,-1,-1,1,1,1],[1,0,0,0,1,1,1,0,0,1,0],[0,1,0,1,0,1,0,1,0,0,1]];
const row=[0,1,2,6],col=[0,1,2,3];
const det=A=>A.length?A[0].reduce((s,x,j)=>s+(-1)**j*x*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0):1;
const cut=(X,Y)=>X.map(i=>Y.map(j=>B[i][j]));
if(det(cut(row,col))!==1)throw Error("pivot");
for(let i=0;i<11;i++)for(let j=0;j<11;j++){
 if(!row.includes(i)&&!col.includes(j)&&det(cut([...row,i],[...col,j])))throw Error("rank");
 if(i===j&&Math.abs(B[i][i])!==1)throw Error("unit");
 if(i<j&&B[i][j]*B[j][i]!==4*+(i===0&&j===1))throw Error("pair");
}
```
