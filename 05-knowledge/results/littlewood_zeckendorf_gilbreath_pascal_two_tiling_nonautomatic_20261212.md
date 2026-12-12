# Two Pascal triangles, one Fibonacci tape that cannot read both

The attached Zeckendorf diagram stacks intervals of lengths 55, 34, 21, and so on. In digit coordinates the recursion is literal: legal m-bit words (no 11) partition into 0 followed by a legal (m−1)-bit word, or 10 followed by a legal (m−2)-bit word. Size is F_(m+2). Only the boundary bit of a selected prefix is needed to tell whether the next bit may be one. This is the positional counterpart of the [Ferrers stripe lanes](./ferrers_zeckendorf_stripe_lanes_20261203/README.md); it does not identify its bit with the geometric color cursor. It links to the repository's [Gilbreath Lucas sea](./gilbreath_fermat_platonic_20260926.md), [Turing/CA/tournament lenses](./lenses_tm_ca_fractran_tournaments_20261101.md) and [tournament cube packing](./tournament_cube_zeckendorf_ferrers_packing_20261209.md) by separating what a finite marked tape can actually recognize.

## A native Fibonacci Pascal board and the physical difference board

Two binary lower-triangular matrices have near-identical algebra:
```
P(r,j) = binomial(r,j) mod 2.
Z(r,j) = 1 if the Zeckendorf support of j is contained in that of r.
```
The first is ordinary binary digit containment, by the characteristic-two identity (1+X)^r=product over the one-bits 2^i of (1+X^(2^i)). The second is the native Fibonacci digit-containment read. Both **square to the identity over F_2**, even on every finite leading square: the intermediate supports are all subsets between two nested supports, so there are 2^d of them, for d the number of optional bits. Each subset of a legal Zeckendorf word remains legal. A subset also has no larger numerical value, so finite leading squares retain the whole computation.

Yet they are not the same matrix. At row 3 the actual difference stencil is 1111, while 3 has Zeckendorf word 100 and its native row is 1001 (in column order 0 through 3). At this first mismatch, even the operator identities and the row endpoint marks agree but the two interior cells differ.

## A finite-state boundary

Z(r,j) is recognizable by a fixed automaton scanning the two padded Fibonacci addresses in parallel: validate legality and forbid a one on the j tape paired with a zero on the r tape. **No fixed synchronous finite automaton on those same Fibonacci addresses can recognize P(r,j)**, or even nonzero binomial coefficients modulo any fixed prime p.

Indeed, if the support relation were regular, “row has exactly two accepted columns” would be regular as well, by intersection, complement and projection of synchronized regular relations, requiring distinct column values and no third one. Leading zero padding does not change this argument: after projection normalize addresses by deleting leading zeros. The characteristic-p factorization of (1+X)^r into digit factors shows that the number of nonzero entries is the product of (base-p digit + 1), because every factor has exponent digit less than p and digit choices have distinct sums. Exactly two entries therefore singles out the r=p^k. By contrast on the native board exactly two entries singles out the Fibonacci place values F_i, a regular one-one language.

An elementary pumping argument excludes regularity of Zeckendorf representations of the p^k. An infinite regular language would contain pumped words u v^k w for every k>=1, with fixed nonempty v. Their standard values N_k grow and satisfy N_(k+1)/N_k -> phi^|v|. To see this, divide the value of a word of length m by phi^m and apply Binet's formula: the normalized value tends to a positive constant along these pumped words because their digits converge at every fixed distance from the leading end to u v^infinity. The leading digit is one, and the geometrically decreasing tail is uniformly summable. If all N_k were powers of p, their ratios would belong to the discrete set p^Z, forcing phi^|v|=p^a. This is impossible: the conjugate of phi has modulus less than one, while the conjugate of p^a has the same modulus as p^a>1. Thus direct synchronized finite memory fails, though an unrestricted Turing tape can compute the number and use its base-p digits. The obstruction is about this coordinate read, not computability or every possible physical gluing.

## A literal marked tournament embedding

For the first M rows of either triangle, keep the spine 0→1→...→M+1. Cell (r,j), 0<=j<=r<M, controls the free chord {j,r+2}; point it forward iff the cell is one. This is a bijection from the triangular entries onto all free chords. Complement the entries to obtain the partner tiling; the two labeled boards agree exactly on the spine, as in the [recursive agreement-path metagraph](./euler_metagraph_agreement_path_exact_recursive_closure_20261212.md). Deleting the last vertex deletes exactly the last matrix row. Thus each coordinate convention defines a coherent sequence of marked tournaments and their complementary partners, but the native word recognizer cannot replay the other marked line. This encoding says no more about an unmarked class than its allowed relabeling provides, and in particular does not prove a Lonely Runner bound.

## What Gilbreath would still need

For arbitrary integer initial data, one absolute difference reduces mod 2 to the XOR of its two parents. The actual depth-r row is therefore the P stencil mod 2. For primes the initial parity is 0 at 2 then constantly 1, so the first column is automatically odd at every positive depth. Even the wrong Z stencil gives the same first parity on that initial word, since its nonzero row totals are also even. This illustrates exactly why a parity-only repair cannot establish equality to one: the initial word 2,3,7 has the same parity but its second first-column entry is |4−1|=3. The older [sign chamber work](./ramanujan_gilbreath_next_gap_pascal_capacity_20261212.md), unlike the bare binary word, retains inequalities capable of detecting magnitude.

```js
const F=[0,1,1];for(let i=3;i<=15;i++)F.push(F[i-1]+F[i-2]);
function z(x){let out=0;for(let i=F.length-1;i>=2;i--)if(x>=F[i]){out|=1<<(i-2);x-=F[i];}return out;}
const rows=(M,f)=>Array.from({length:M},(_,r)=>Array.from({length:r+1},(_,j)=>+f(r,j)));
const P=rows(89,(r,j)=>(j&r)===j),Z=rows(89,(r,j)=>(z(j)&z(r))===z(j));
const first=P.findIndex((p,r)=>p.join()!==Z[r].join());
if(first!==3)throw Error(first);
for(const T of [P,Z])for(let r=0;r<T.length;r++)for(let j=0;j<=r;j++){
 let b=0;for(let k=j;k<=r;k++)b^=T[r][k]&T[k][j];
 if(b!==+(r===j))throw Error("involution");
}
const binaryP=P.flatMap((p,i)=>p.reduce((a,b)=>a+b,0)===2?[i]:[]);
const fibP=Z.flatMap((p,i)=>p.reduce((a,b)=>a+b,0)===2?[i]:[]);
if(binaryP.join()!=="1,2,4,8,16,32,64"||fibP.join()!=="1,2,3,5,8,13,21,34,55")throw Error("one digit");
console.log({first,ordinary:P[first],native:Z[first],binaryP,fibP});
```
