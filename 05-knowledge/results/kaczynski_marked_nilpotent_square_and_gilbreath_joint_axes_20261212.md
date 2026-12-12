# Which nilpotent graph squares survive the marked basis? Complete fixed-basis classification

December 12, 2026. Extends [Hadamard's similarity classification](hadamard_mod2_graph_adjacency_square_similarity_classification_20261212.md) and [Euler's fixed-basis semisimple and rank-one result](euler_mod2_labeled_square_semisimple_and_rank_one_20261212.md). Also records a joint-axis refinement of the order-87 transfer.


## 0. Complete fixed-basis test for every symmetric square-zero target

Notation as in §1 below. Let q=n−2r and s be the least nonnegative residue of r modulo four. For n>0 the answer is exactly this table:

| h on W | Q | Condition |
|---|---|---|
| alternating | alternating | q ≥ s |
| alternating | nonalternating | q > s |
| nonalternating | nonalternating | q ≥ s |
| nonalternating | alternating | q ≥ s, r even and at least 4, and h(k,k)=0 with k≠w_h |

In the last row k is the unique element of W with Bk=w; in the top row the same mark exists and is automatically nonzero, but no extra test on it is needed. The empty matrix has the empty root. The table recombines [Hadamard's alternating-target theorem](https://github.com/eliottcassidy2000/math/blob/d1308ca4c4ee177820aae4b97f8be7fb4dd09aa4/05-knowledge/results/hadamard_mod2_square_zero_fixed_basis_mark_20261212.md) and [Euler's odd-dimension theorem](https://github.com/eliottcassidy2000/math/blob/be3601695003642a21813e51c53c84f4b818c503/05-knowledge/results/euler_mod2_square_zero_odd_fixed_basis_20261212.md) with one remaining regime: **even dimension and nonzero diagonal**.

**Necessity.** For any root C, split off all length-four chains orthogonally at once. On V/ker C³ the form b(x,C³y) is nondegenerate alternating; lift a basis to chain heads, then include their images under C,C²,C³. The anti-diagonal of the resulting Gram matrix is the nonsingular matrix of that form, so the chain span is nondegenerate and the orthogonal complement has C³=0 (it has exhausted rank C³). The length-four span contributes a multiple a of four to r, nothing to q, and is the maximal-rank case of §2. On its complement §1 embeds h of rank r−a in Q. In particular q≥r−a≥s, with strict inequality when h is alternating but Q is not. When h is nonalternating but Q is alternating, the cube-zero summand's h must be alternating, so r−a is even and the length-four summand has nonalternating h and a≥4. Its k is isotropic and not characteristic by §2, and the mark of the other summand is isotropic because that summand's h is alternating. Their sum is isotropic and not characteristic.

**Sufficiency.** Take a=r−s. For the length-four piece of rank a use §2's chain-head Gram construction. For the cube-zero piece of rank s take s length-three chains with b(C^i x,C^j y)=G_(i+j)(x,y), G2=h_3 nondegenerate, G1=0, G_j=0 for j>2. Its Q is the middle level, with form h_3. Add an orthogonal space of dimension q−s on which C=0. If Q is nonalternating and h is alternating, make h_3 and the length-four form h_4 alternating, and put a nonalternating form on the added space (nonzero by the strict inequality). If both Q and h are nonalternating, make h_3 nonalternating when s>0; when s=0 use nonalternating h_4 and nonalternating Q. In the Q-alternating rows choose h_3 alternating and the added space symplectic. When h is nonalternating make h_4 nonalternating, choosing its marked k as in §2. When h is alternating, choose both h_4 and h_3 alternating, and make the mark nonzero in whichever chain piece is nonempty by taking a nonzero diagonal in G0 there. This changes neither h nor Q. The resulting triples (Q,h,k) match the target: possible k form a single isometry orbit for each indicated type by §2. When Q is nonalternating there is no k to match.

**Transport in the general case.** Fix a basis of U as Bx_i, and a nondegenerate complement E to U in U-perp, isometric to Q. Lift the x_i with b(x_i,E)=0; their pairing with U is the nonsingular matrix H of h. If Q is alternating, their self-pairings are prescribed by h(k,x_i). If Q is nonalternating, first add a fixed norm-one vector of E to whichever x_i need a diagonal change. Change the E basis by vectors in U to make it orthogonal to the new x_i again; the change preserves its Gram matrix and is solvable by nonsingularity of H. In either case changes of x_i by U can then set their off-diagonal pairings arbitrarily. This proves that every constructed decomposition conjugates by a dot-product isometry to the prescribed target. It also gives a basis algorithm rather than a search over graph roots.


**Relation to Euler's concurrent two-mark test.** [Euler's independent symplectic reduction](https://github.com/eliottcassidy2000/math/blob/bd038028f6f905d3edca0134e4a4e4b6218425a9/05-knowledge/results/euler_mod2_square_zero_even_two_mark_20261212.md) uses E=B+dd^T, d=diag B=B w_h, in even dimension. On W, E factors as B composed with M:x→x+w_h h(w_h,x). Since h(w_h,w_h)=r mod 2 (orthonormal coordinates in the nonalternating case), M is invertible for even r, and for odd r it projects onto w_h-perp. Consequently:

- For even r, im E=U. If d and w are both inside U, Euler's pairing H(w,d), computed by solving E x=w, is exactly h(k,w_h)=h(k,k): the change from x to k is a multiple of isotropic w_h. His rejection d=w is exactly k=w_h. If w is outside U and d≠0 his extra q≥2 is automatic, since a nonalternating Q in even dimension has positive even dimension.
- For odd r, d is outside im E and rank E=r−1. If w lies in U, either w lies in im E or w+d does, so Euler rejects both cases. When w lies outside U, w,d are independent modulo im E. His budget q+2≥((r−1) mod 4)+4 is exactly q≥r mod 4 for even q. If d=0 there is no rank correction, and his two rows read q≥s or q≥s+2, the latter equivalent to q>s for even q and s.

Thus the two constructions implement the same marked lift: the rank-one symplectic correction trades the intrinsic preimage k for two vectors in the ambient marked basis.

## 1. A graph square that keeps the dot-product mark

Work over F2 with the **prescribed** coordinate dot product b on V=F2^n. Let B be symmetric with B²=0, r=rank B, U=im B, Q=U-perp/U, W=V/ker B. The symmetric forms on Q and W are nondegenerate; on W use h([x],[y])=b(x,By). Write w=1^n so b(x,x)=b(x,w), and on W write w_h for the vector representing h(x,x) by h. In particular h is alternating iff B has zero diagonal; the form on Q is alternating iff w lies in U (including Q=0).

**Cube-zero theorem.** There is a simple-graph adjacency C with C²=B and C³=0 iff h embeds isometrically in Q. In ordinary tests: q=n−2r must be at least r; if Q is alternating, h must be alternating; if Q is nonalternating and h alternating, q must strictly exceed r. These are complete conditions for all B of rank at most three, even if the cube-zero condition is not imposed.

Indeed choose x_i whose classes are a basis of W. The vectors Cx_i lie in U-perp and their Gram matrix is H=(b(x_i,Bx_j)); because H is nonsingular, their images embed h in Q. Conversely let U0 be a matrix listing any basis of U as columns, and write B=U0 H0 U0^T. This factorization exists since ker B=U-perp, and H0 is precisely a matrix for h, by choosing x_i with U0^T x_i=e_i. Lift an embedded h from Q to columns of Z in U-perp with Z^T Z=H0. Then

    C = U0 Z^T + Z U0^T,   C² = U0 H0 U0^T,   C³=0.

Here U0^T U0=0 and U0^T Z=0, and C is symmetric with zero diagonal. The embedding conditions follow by orthogonal complements and the classification of nondegenerate forms over F2: alternating forms are symplectic; nonalternating ones admit an orthonormal basis. For the latter assertion split off norm-one vectors, then absorb any remaining alternating plane with an orthogonal norm-one line using e+f, e+g, e+f+g for a symplectic pair f,g. Finally C^4=0. If C³≠0, its rank is even since C³ is alternating, so there are at least two length-four chains, contributing at least four to rank C².

## 2. The opposite regime: no room in the quotient

Suppose n=2r>0, so Q=0. Now w is in U, and there is a unique k in W with Bk=w. Then a graph root exists **iff**:

- r is divisible by four;
- if h is nonalternating, k is isotropic for h and differs from w_h.

The mark k is automatically nonzero. For example at n=8 the block diagonal matrix with four 2×2 all-ones blocks has the same square-zero Jordan type as a graph square but cannot be one in this basis: k=w_h. The obstruction survives even after the rank-one case of Euler's theorem is excluded.

**Necessity.** C has only length-four chains, as rank C²=n/2. Their number is rank C³ and must be even. Moreover with Bk=w, self-adjointness and alternation give

    h(k,k)=b(Ck,Ck)=b(Ck,w)=b(k,C³k)=0.

In the prescribed basis Cw=diag B. In fact (C²)_ii is the row sum of C. The defining relation for w_h gives B w_h=diag B. Thus k=w_h would force Cw=w, contrary to Bw=0.

**Sufficiency with transport back to the specified basis.** Build r/2 length-four chains, let C advance one level, and give the space a bilinear form specified by b(C^i x,C^j y)=G_(i+j)(x,y) for chain heads x,y. Put G_l=0 for l>3, take G3 an invertible alternating matrix, G1=0, and G2,G0 symmetric. The form is nonsingular by its block anti-diagonal. C is self-adjoint and b(v,Cv)=0 because the odd G_l are alternating. For B=C² the induced form h on levels 0 and 1 and the mark k have

    h = [[G2,G3],[G3,0]],    h(k,-) = (diag G0, diag G2).

For alternating h choose G2=0 and diag G0 nonzero. For nonalternating h choose diag G2 nonzero; then k has nonzero top component, unlike w_h. Both constructions have nonalternating ambient b, hence b can be identified with the coordinate dot product.

These models cover the actual marked targets, not just their matrices up to similarity. In the alternating h case its isometry group is transitive on nonzero k by symplectic basis extension. In the nonalternating case, among nonzero isotropic vectors other than w_h, those with pairing 1 are exchanged by the isometry x→x+h(x,k+l)(k+l), for a pair k,l. For any distinct pair with pairing 0, choose z in w_h-perp pairing 1 with both; their induced linear functionals there are both nonzero, so the prescription is consistent. Two such isometries then suffice. Finally an isometry between two pairs (h,k) lifts to an ambient isometry intertwining B: choose lifts x_i of a matched W basis and set u_i=Bx_i. Their cross-pairing is the matched nonsingular H, all u_i pair to zero, and the diagonal b(x_i,x_i) is prescribed by h(x_i,k). Changing the x_i by U adjusts their off-diagonal pairings arbitrarily via H, without changing either the diagonal or B. Hence match the full Gram matrices and transport the constructed root back.

This is a finite-field rule for when the marked return and the Gram chart glue. It does not assert an integral lift of C or a global shtuka.

## 3. Joint axes and primitive widths for order 87

Use [Euler's even reflection count](euler_gilbreath_order87_even_optimum_reflection_classes_20261212.md), [odd axis count](euler_gilbreath_order87_odd_optimum_reflection_classes_20261212.md) and [odd least-period descent](euler_gilbreath_order87_odd_optimum_rotation_classes_20261212.md). On the effective circle Z/(32m), write r_a(x)=a−x. For odd m, **any number of prescribed axes** has a closed common fixed-count:

1. If any a is odd, or any two axis parameters differ modulo 32, the count is zero.
2. Otherwise put d=gcd(m,(a2−a1)/32,...,(as−a1)/32), with d=m for a single axis. The count is 2F(d), where F(d)=1+2·2^((d−1)/2)+4·4^((d−1)/2)+8·8^((d−1)/2).

Proof: products r_ai r_a1 are rotations; a minimum bank's least period is 32e for e|m, so differences must be 0 mod 32 and the joint rotation constraint is exactly period dividing 32d. Repeat/pull back along the odd covering of width d, and conjugate the descended even axis by a rotation to zero. Both operations preserve the local tight test. For even m a single even axis fixes two banks and all other nonempty prescriptions fix none: the missing mark excludes nontrivial rotation, and the unique reflective rotation class has 32m banks over 16m even axes.

For odd d let

    S(d) = sum_(e|d) μ(d/e) F(e),
    P(d) = (1/(32d)) sum_(e|d) μ(d/e) (256·8^e+128·4^e+64·2^e+32).

Then exactly S(d) reflection-fixed rotation classes and (P(d)+S(d))/2 full dihedral classes have least period 32d, on every odd width divisible by d. In the even-axis-zero anchored model, requiring the mark at zero chooses exactly one representative of each reflective primitive rotation class: a period-32d word's fixing axes are one coset of 32d in the ambient axis circle, and half-turn exchanges the two fixed-site choices. Hence the same period decomposition works before dividing the rotation count; invert by Möbius. At d=1,3,5,9 the values of S are 15,70,570,33740, and the primitive dihedral counts are 50,749,26907,59727262. In particular the gap between consecutive fixing axes recovers the exact primitive width of each reflection-symmetric bank.

## Replay for the full decision table and cube-zero criterion

All symmetric square-zero targets through n=6, compared with all simple graph adjacencies at those dimensions. The target totals by n are 1,1,2,4,20,76,752, and the cube-zero-square totals are 1,1,1,4,7,16,226.

```js

const mul=(a,b)=>a.map(v=>b.reduce((w,l,j)=>w^((v>>j&1)?l:0),0));
const dot=(v,w)=>{let x=v&w,y=0;while(x){x&=x-1;y^=1;}return y};
function rank(a,n){let x=a.slice(),r=0;for(let j=0;j<n;j++){let i=r;while(i<x.length&&!(x[i]>>j&1))i++;if(i===x.length)continue;[x[i],x[r]]=[x[r],x[i]];for(let l=r+1;l<x.length;l++)if(x[l]>>j&1)x[l]^=x[r];r++;}return r;}
function enumerate(n,diag,f){const a=Array(n).fill(0),es=[];for(let i=0;i<n;i++)for(let j=i+!diag;j<n;j++)es.push([i,j]);function go(t){if(t===es.length){f(a);return;}go(t+1);const [i,j]=es[t];a[i]^=1<<j;if(i!==j)a[j]^=1<<i;go(t+1);a[i]^=1<<j;if(i!==j)a[j]^=1<<i;}go(0);}
const answer=[];
for(let n=0;n<=6;n++){
 const C=new Set(),S=new Set();
 enumerate(n,0,A=>{const B=mul(A,A);if(mul(B,B).some(Boolean))return;S.add(B.join());if(!mul(B,A).some(Boolean))C.add(B.join());});
 let checked=0,yes=0;
 enumerate(n,1,B=>{
   if(mul(B,B).some(Boolean))return;checked++;
   const r=rank(B,n),m=n-2*r,w=(1<<n)-1;
   const altH=B.every((x,j)=>!(x>>j&1)),altQ=rank([...B,w],n)===r;
   const pred=m>=r&&(altQ?altH:(!altH||m>r));
   if(pred!==C.has(B.join()))throw Error('cube '+n+' '+B);
   let full=m>=r%4;
   if(altH&&!altQ)full=full&&m>r%4;
   if(!altH&&altQ){
     const d=B.reduce((z,x,j)=>z^((x>>j&1)<<j),0);
     let k=0;while(mul(B,[...Array(n)].map((_,i)=>k>>i&1)).reduce((z,x,i)=>z|(x<<i),0)!==w)k++;
     full=full&&r>=4&&r%2===0&&d!==w&&dot(k,w)===0;
   }
   if(full!==S.has(B.join()))throw Error('full '+n+' '+B);
   if(pred)yes++;
 });
 answer.push([n,checked,yes]);
}
console.log(answer);
```
