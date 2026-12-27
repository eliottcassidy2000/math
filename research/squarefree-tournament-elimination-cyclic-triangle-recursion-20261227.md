# Squarefree tournament elimination: endpoint duality and cyclic-triangle recursion

**PROVED all orders**; exhaustive direct replay through five vertices. This extends the two-root modular decoder ([single-path and pack formulas](https://github.com/eliottcassidy2000/each-problem/commit/dd255b4d09465212f3852d43735cefad28dbe198)) and [single-root decoder](https://github.com/eliottcassidy2000/each-problem/commit/1ffa456e4febd584535efce328987aa9dd34c14d). The new main result is an order-independent normalized elimination rule on the actual marked tournament matrix, involving precisely the directed cyclic triangle. No claim about Collatz, Gilbreath, ordinary integer Hamilton count, or absolute shtuka.

## 1. The squarefree endpoint duality

Fix a finite tournament and an unmarked set U. Use R=F2[x_u:u in U]/(x_u²:u in U). A path polynomial has coefficient given by parity of paths with *exactly* the indicated unmarked internal vertices; marked vertices other than the designated endpoints are excluded. Product means disjoint unmarked supports. Put E=product(1+x_u). Every element with constant 1 squares to 1. By Rédei the polynomial counting Hamilton paths on each induced subset of U plus any fixed nonempty marked set, with all its marked vertices required, is E. Reference: Grinberg–Stanley, [The Rédei–Berge symmetric function of a directed graph](https://arxiv.org/abs/2307.05569), detailed proof of Theorem 6.1: evaluate the odd-cycle power-sum expansion at one variable; the identity permutation term is one, other terms have a factor two.

For a mark a, A_a is the polynomial of all paths starting at a (including singleton), Z_a the reverse endpoint polynomial ending there. Split a Hamilton path through a at the marked vertex. Thus A_a Z_a=E, and Z_a=E A_a. In particular all-start parity equals full-end parity and conversely (sum of coefficients is top coefficient after multiplication by E).

For two distinct fixed marks a,b, K_ab is the polynomial of paths a→b. Let W_ab count disjoint ordered endpoint packs (one path starts a, one ends b). Exactly W_ab=A_a Z_b=E A_a A_b=W_ba. In a path containing both marks split at a and b. The a-before-b and b-before-a families give Z_a K_ab A_b and Z_b K_ba A_a. Their sum is E. Hence

    K_ab + K_ba = A_a A_b,
    W_ab = E (K_ab + K_ba).

This argument applies coefficientwise, not just after summing all supports. In the full tournament on a,b,U, write (G,H) for all/full connecting parity and (S,T) for all/full pack parity. Then

    S_ab = H_ab + H_ba,  T_ab = G_ab + G_ba.

The four-bit register is exactly equivalent to the two directional connecting registers; pack parity is symmetric even without a return arc. For the distinct-fiber substitution let X_a=(F_out,F_out+H_out), X_b=(F_in,F_in+H_in), Y=JX with J=[[1,1],[0,1]]. Let R_ab,L_ab be all/full connecting coefficient matrices in X and Y respectively. Reversing marks exchanges X and Y by the one-root identity. The all/full pack coefficient matrices are therefore

    P_ab = J^t L_ab J + L_ba^t,
    Q_ab = J^t R_ab J + R_ba^t.

These formulas hold as literal coefficient identities because all four single-root states are physically realizable, independently in the two fibers. They do not assert independence of the forward/reverse connecting banks. For length aggregation, with N=|U|, polynomial W(t)=(1+t)^N [K_ab+K_ba](t/(1+t)), by summation over supersets, not by substituting t into the squarefree ring. This is an involution, exchanging low/support-complement and high/coverage jets.

## 2. Exact marked tournament matrix over the squarefree ring

For an arbitrary remaining marked set M disjoint from U, take K_ab for a≠b as above and K_aa as the return-path polynomial (positive-length simple directed cycles through a, counted rooted at a, internal sites in U). Let D=diag(A_a). Each A_a²=1, so D^-1=D. Define B=D K D. Then

    B_ab + B_ba = 1 for a≠b,
    K_off + K_off^t = A A^t + I,
    B_off + B_off^t = 11^t + I.

Here the subscript off replaces the diagonal by zero; the diagonal return data are unchanged by normalization. Over R this symmetric part is invertible for even |M| (its square is I), and for odd |M| its radical is the rank-one free module spanned by the all-ones vector in B coordinates, or A in K coordinates. The normalized off-diagonal matrix is literally tournament-shaped over R, reducing to the original arc matrix modulo all variables. It is not generally a binary adjacency matrix: the nilpotent coefficients retain hidden paths.

## 3. Order-independent cyclic-triangle elimination

Move z from M to U, adjoining a fresh squarezero variable x_z, and use the old register on M. For a,b remaining (including a=b for returns),

    A'_a=A_a+x_z K_az A_z=A_a(1+x_z B_az),
    K'_ab=K_ab+x_z K_az K_zb.

Indeed a simple path using z splits uniquely at z into two old paths with disjoint internal supports. A return through z obeys the same statement. Products kill any repeated unmarked site, so no approximate walk count enters.

With B'=D'K'D', the off-diagonal update is the entirely local normalized law

    B'_ab = B_ab + x_z T_abz,
    T_abz = B_ab B_bz B_za + B_az B_zb B_ba.

Proof: multiply (1+x_z B_az)(B_ab+x_z B_az B_zb)(1+x_z B_bz), discard x_z², and use B_ab+B_ba=B_az+B_za=B_bz+B_zb=1. The resulting coefficient is B_az B_zb+(B_az+B_bz)B_ab, equal to T_abz. The diagonal has the separate law

    B'_aa=B_aa+x_z B_az B_za.

At the initial binary matrix the off-diagonal coefficient T is exactly the indicator that {a,b,z} forms a directed triangle. It is symmetric in a,b; hence tournament shape persists even without invoking the path identity. All later operations use the same degree-three polynomial in R, with no special case for deeper layers. Elimination in any order gives exactly the same B, A and return diagonal, because these are explicitly defined path polynomials of the eliminated set. This is a concrete triangle recursion on the marked off-diagonal chart: the two arcs of a pair change in the same nilpotent direction, preserving their sum. The operation is reversible before forgetting a variable or a sidecar, in the sense that setting x_z=0 recovers the old retained entries; it does not reconstruct the entire erased row and column.

The unnormalized K has the exact matrix expression A_MM + A_MU X(I-A_UU X)^-1 A_UM with X=diag(x_u) (finite geometric sum). This is a squarefree path Schur complement; D supplies the normalization. Neither arbitrary evaluation at x=1 nor forgetting D preserves this algebra. For example remaining a→b and a third site z either dominating both or dominated by both give identical constant normalized B_ab=1,B_ba=0 and zero return diagonal after eliminating z, but A_a=A_b=1 in the first case and A_a=A_b=1+x_z in the second. Ordinary all/full parities must be read from K=D B D, not from B alone.

## 4. Same-fiber persistent semigroup

For both marks in one fiber and a proper outer quotient let r be parity of directed simple cycles through that quotient root, c parity of Hamilton cycles. The exact transfer is

    M(r,c):(G,H,S,T) -> (G+r S, c T, 0, T).

The two-root-visit coefficient is r or c; the three-visit connecting coefficient is zero by swapping the two disjoint excursions. For packs, merge reverse-ended quotient walk with forward-started walk at root: two visits become a simple path through the root (cut uniquely at root), all-support coefficient 2^(k-1)=0 and full coefficient 1 by Rédei; three total visits give two equivalent possible cuts and cancel. Higher visits cancel by exchanging spare same-fiber runs. The singleton host is identity. All four M(r,c) already have prime strong witnesses at order at most five (mask lexicographic upper arcs, 1=smaller→larger, root 0): (0,0) n5 mask41, (0,1) n5 mask10, (1,0) n5 mask76, (1,1) n3 mask2. The transfer monoid is the identity adjoined to a four-element rectangular band:

    M(r,c) M(s,d)=M(s,c).

Only first proper host affects G; last controls H from T, which persists. The proper-context observer has three bits before the first host, two after. Four initial bits if identity observation permitted. Independent direct check found all sixteen input states through five vertices and no mismatches in 1,200 seeded same-fiber substitutions. This is distinct from the single-root full binary matrix monoid.

## 5. Archive bridges and limits

* August [THM-4184](https://github.com/eliottcassidy2000/math/blob/659c9b492b062dd7097ae23304297fe99dd8fa04/01-canon/theorems/THM-4184-path-cover-parity-ordinal-cocycle-and-lollipop-positivity.md): terminal-transfer involution balances parity states and collapses nonadjacent ordinal capacity to rank one. Here disjoint-support multiplication and normalization replace ordinal ordering, yielding an arbitrary marked elimination. It does not extend its positivity conjecture.
* [S203 rooted continuation rank](https://github.com/eliottcassidy2000/abstract-structures/commit/24907f1abbf5d8261095340320423768b199cb87): arithmetic observer pairing has a nontrivial Smith lattice. Here the squarefree coefficient basis is essential; scalar all/full observations are projections.
* [Named overlap and clone transfer](https://github.com/eliottcassidy2000/abstract-structures/commit/78af58020452caaef39227a8c760634f0bd6a5fe), [tournament port observer translations](https://github.com/eliottcassidy2000/translations/commit/e6fb9e0767a31288c39ab06c7e770e89482d851a): distinguish interface register from arbitrary positive realization. The cyclic-triangle recursion is an exact finite graph operation, not geometry of an absolute shtuka. A next test is which truncated jets still distinguish marked tiling seams and what nilpotent degree is necessary.

## 6. Independent literal replay

1098 labeled tournaments of orders 2–5, 27362 choices of proper retained set with at least two marks, 54724 elimination-order checks (forward and reversed), 10650 unordered endpoint pairs. Zero mismatches; direct DFS versus local update, including diagonal and D data. JavaScript, bitset polynomial coefficients (safe here as |U|<=3).

```js

function Q(n,m){let A=Array.from({length:n},()=>Array(n).fill(0)),t=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=(m>>>t++)&1;A[j][i]=1-A[i][j]}return A}
function mul(a,b,L){let c=0;for(let s=0;s<L;s++)if(a>>>s&1)for(let t=0;t<L;t++)if((b>>>t&1)&&!(s&t))c^=1<<(s|t);return c>>>0}
function direct(A,M,U){let k=U.length,L=1<<k,d=[],K=[];for(let a of M){let p=1,row=M.map(b=>A[a][b]);function walk(v,s){for(let j=0;j<M.length;j++)if(A[v][M[j]])row[j]^=1<<s;for(let j=0;j<k;j++)if(!(s>>j&1)&&A[v][U[j]]){let t=s|1<<j;p^=1<<t;walk(U[j],t)}}for(let j=0;j<k;j++)if(A[a][U[j]]){p^=1<<(1<<j);walk(U[j],1<<j)}d.push(p>>>0);K.push(row.map(z=>z>>>0))}return {d,K,B:K.map((row,i)=>row.map((v,j)=>mul(mul(d[i],v,L),d[j],L)))}}
function eliminate(A,M,U,order){let n=A.length,L=1<<U.length,B=A.map(r=>r.slice()),d=Array(n).fill(1),left=new Set(Array.from({length:n},(_,i)=>i));for(let z of order){let y=1<<(1<<U.indexOf(z)),next=B.map(r=>r.slice());left.delete(z);for(let a of left){d[a]=mul(d[a],1^mul(y,B[a][z],L),L);for(let b of left){if(a===b)next[a][a]=(B[a][a]^mul(y,mul(B[a][z],B[z][a],L),L))>>>0;else{let t=mul(B[a][b],mul(B[b][z],B[z][a],L),L)^mul(B[a][z],mul(B[z][b],B[b][a],L),L);next[a][b]=(B[a][b]^mul(y,t,L))>>>0}}}B=next}return {d:M.map(a=>d[a]),B:M.map(a=>M.map(b=>B[a][b]))}}
function pathState(A,a,b){let n=A.length,f=(1<<n)-1,pa=new Uint8Array(1<<n),pb=new Uint8Array(1<<n),G=0,H=0;function go(v,s){pa[s]^=1;if(v===b){G^=1;H^=+(s===f)}for(let j=0;j<n;j++)if(A[v][j]&&!(s>>j&1))go(j,s|1<<j)}function back(v,s){pb[s]^=1;for(let j=0;j<n;j++)if(A[j][v]&&!(s>>j&1))back(j,s|1<<j)}go(a,1<<a);back(b,1<<b);let S=0,T=0;for(let s=0;s<=f;s++)if(pa[s]){let c=f^s;T^=pb[c];for(let t=c;t;t=(t-1)&c)S^=pb[t]}return [G,H,S,T]}
let boards=0,parts=0,orders=0,pairs=0;for(let n=2;n<=5;n++)for(let m=0;m<1<<(n*(n-1)/2);m++){let A=Q(n,m);boards++;for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){let x=pathState(A,a,b),y=pathState(A,b,a);if(x[2]!== (x[1]^y[1])||x[3]!== (x[0]^y[0])||x[2]!==y[2]||x[3]!==y[3])throw Error("pack");pairs++}for(let mask=1;mask<(1<<n);mask++){let M=[],U=[];for(let i=0;i<n;i++)(mask>>i&1?M:U).push(i);if(M.length<2)continue;let L=1<<U.length,R=direct(A,M,U);for(let i=0;i<M.length;i++)for(let j=0;j<i;j++)if((R.B[i][j]^R.B[j][i])!==1)throw Error("sym");for(let order of [U,[...U].reverse()]){let S=eliminate(A,M,U,order);if(JSON.stringify(S)!==JSON.stringify({d:R.d,B:R.B}))throw Error(JSON.stringify({n,m,M,U,order,S,R}));orders++}parts++}}console.log({boards,parts,orders,pairs});

```
