# The actual star's second-torsion field collapses to six squareclasses, and the untwisted genus-17 product admits a common invariant Lagrangian

2026-12-22. Extends our [genus-17 star splitting](https://github.com/eliottcassidy2000/math/blob/aca6db651e433a0631f2785dbc0ae326d370c62b/research/heraclitus-erdos-star-genus17-complete-elliptic-chebyshev-split.md), the peer second-step Galois shear criterion, and [Gauss's generic independent-branch collision veto](https://github.com/eliottcassidy2000/math/blob/872014aaa7dffae695920760edb110dc7b9b48c9/research/gauss-universal-kummer-character-mod4-collision-no-invariant-lagrangian.md). The veto DOES NOT survive the untwisted one-parameter star specialization. Independent phase twists restore a veto.

## Actual rational branch chart

Over a field of characteristic zero containing the deck parameter, write the normalized star as z²=3(1-u²), t=z/(u+1). The three outer phases are the 120-degree rotations of one point on this conic: (u,z) maps to ((-u-z)/2,(3u-z)/2). In the rational parameter t it maps to (t+3)/(1-t); the second iterate is (t-3)/(t+1). (One may choose signs of z on the phases to obtain this orientation.) The four branch marks of x are
    d1=t², d2=((t+3)/(1-t))², d3=((t-3)/(t+1))², d4=-3.
Here t is a parameter of the spacing, not the deck coordinate of the covering curve; call that coordinate T. Assume all four d distinct, nonzero, with t not a pole. Take phase equations sqrt(D_i (T²-d_i)) with D_i nonzero. For a subset I set D_I=prod D_i. The degree-32 cover of x=T² has factors indexed by I and deck bit eps:
    C_(I,eps): y²=D_I x^eps prod_(i in I)(x-d_i).
Keep only degree >=3. Their principally polarized Jacobian product A has 15 genus-one factors and one genus-two factor, dimension 17. This is the actual character/deck product BEFORE replacing the genus-two by its odd degree elliptic splitting; the full cover is isogenous to this product. We are computing A[4], not the 4-torsion of the full cover Jacobian across a dyadic isogeny.

## Field equality, not just a cardinality upper bound

For a split monic odd-degree hyperelliptic curve y²=prod(x-a_i), standard 2-Kummer evaluation at the branch class P_j=[(a_j,0)-infinity] yields the coordinate a_j-a_i for i!=j and prod_(k!=i)(a_i-a_k) at i=j. These coordinates give the pairing of its half displacement with P_i; a quick justification for the diagonal is that the product of coordinates is a square. The P_i generate J[2], with exactly the all-ones relation, and f_i=x-a_i has divisor 2P_i. Thus every half of every P_j is rational exactly over the field obtained by adjoining square roots of the signed branch differences. This is the usual split 2-descent (see [Hyperelliptic curves and 2-descent, §3](https://www.dpmms.cam.ac.uk/~jat58/hyperelliptic_orbits.pdf) and [Dogra's Kummer x-t description](https://math.mit.edu/~drew/vantage/DograSlides.pdf)); the Weil pairing also forces sqrt(-1). This argument applies to specializations, not only a generic independent-branch theorem.

For odd-degree factors scale X=D_I x, Y=D_I^g y to make them monic; their differences acquire the factor D_I. For an even quartic choose a finite branch a at infinity, c0=D_I prod_(b!=a)(a-b), X=c0/(x-a), Y=c0 y/(x-a)^2. The transformed cubic roots are c0/(b-a), so every signed difference is a product of D_I and original signed differences, modulo squares. It follows that
    K(A[4]) = K(sqrt(-1), sqrt(d_i), sqrt(d_i-d_j), sqrt(D_i) : i<j).
The reverse inclusion is important: the pair odd factors x(x-d_i)(x-d_j) give squareclasses D_iD_j d_i, D_iD_j d_j, D_iD_j(d_i-d_j); the triple odd factor with an added k gives D_iD_jD_k(d_i-d_j), hence D_k by division. This recovers each D_k and then every original difference and d_i. All factors have rational 2-torsion.

Put c=t²+3. Three d_i are squares; d4 has class -3. The differences with d4 all have squareclass c, since t→(t+3)/(1-t) gives t'^2+3=4(t²+3)/(1-t)². The other differences have squareclasses
    d1-d2 ~ c(t-3)(t+1),
    d1-d3 ~ c(t+3)(t-1),
    d2-d3 ~ ct.
Consequently the ENTIRE 4-division field is obtained from just six named classes, -1,3,c,(t-3)(t+1),(t+3)(t-1),t, plus the four phase twists. The generic untwisted degree is 64; with independent twists it is 1024. Over Q(t), independence follows from the distinct irreducible linear factors and t²+3, then -1 and 3. Sharp over Q itself: t=6 gives d=(36,81/25,9/49,-3) and six classes (-1,3,39,21,45,6) span (-1,2,3,5,7,13); twists D=(17,19,23,29) add four new independent generators. No arbitrary curve-level equality of two squareclass fields is being assumed.

## Actual shear matrices and a surprise: common invariant L exists UNTWISTED

Work with D_i=1. For each of the 16 character/deck factors, in a monic odd model choose the first 2g branch classes P_1,...,P_2g as basis, omitting the last finite root. The Weil pairing matrix E has zeros on diagonal and ones off diagonal; E²=I. For the six independent squareclass coordinates k, form B_k whose ij entry is the bit of a_j-a_i (diagonal the derivative product). Then M_k=E B_k is the actual mod-4 half displacement, i.e. sigma=1+2M_sigma, with M_sigma a linear combination of the M_k. No assumption of a symplectic action over a field missing i: the cyclotomic sign gives B+B^t proportional to E, which restricts to zero on isotropic subspaces.

Here is an explicit invariant Lagrangian. Label I by its bitmask 1,2,4,8 and deck bit eps=0 or 1, roots ascending by label (0 first for deck1), replacing the last root by infinity if quartic. In every elliptic block represent P1,P2 as 1,2, and in the genus-two block represent the four basis vectors as 1,2,4,8. The following nine lines are invariant under all six matrices:
    (3,1):1; (5,1):1; (6,1):1;
    (11,0):3; (11,1):1;
    (13,0):3; (13,1):1;
    (14,0):3; (14,1):1.
The remaining eight elliptic planes (counting the two planes within the genus-two block) match in four pairs. Each displayed arrow is a basis-to-basis intertwiner of all six M_k:
    (7,0):(1,2) -> (7,1):(3,2)
    (9,1):(1,2) -> (10,1):(1,2)
    (12,1):(1,2) -> (15,1):(1,14)
    (15,0):(1,2) -> (15,1):(12,10).
The two target planes inside (15,1) are symplectic and mutually orthogonal (in binary coordinates their cross pairing matrix is zero). Every intertwiner preserves the alternating pairing, since it identifies two nondegenerate symplectic 2-spaces over F2. The graph of each is Lagrangian inside that pair, with the signs canceling in characteristic two. Together these give a 17-dimensional isotropic invariant L in A[2]. All A[2] is rational; moreover B=A/L has every 2-torsion point rational: the extension displacement for a lift of l is M_sigma l mod L, zero by construction. The same named L works after specializations of t, since restricting the available squareclass characters only shrinks the action. In particular t=6 gives an actual Q example with maximal rank-6 untwisted field and rational full second torsion.

## The twist obstruction

If the four twist squareclasses are independent modulo the six untwisted ones, the four independent sign characters act by I on precisely the blocks whose mask contains the corresponding label, zero on the others (quadratic twisting changes the mod-4 displacement by the identity). Products of these four operators or their complements project onto every named mask. In particular mask9 consists of the sole E:y²=D_1D_4 x(x-d1)(x+3). On this two-dimensional plane the three possible invariant lines are excluded: the squareclass of the derivative at each of 0,d1,-3 is respectively -3,c,3c (up to squares). These are all nontrivial generically and in the t=6 panel. The derivative test is exactly e(M_sigma P,P)=0 for every sigma, i.e. preservation of the line; each fails. Twists multiply each derivative by a square and do not change these tests. If L is a common invariant isotropic subspace, projection to mask9 must be either zero or the entire plane; the latter is impossible by isotropy. Hence a common invariant Lagrangian cannot exist, as the remaining symplectic dimension is 32 and its maximal isotropic dimension is 16. This gives a real specialization where the same geometric Smith data admit no fully rational second 2-torsion after any first polar quotient.

The conclusion does NOT count rational complete chains subordinated to the residual kernel flag; the constructed L may fail that separately required condition. Nor does it imply rational higher torsion or pointwise Erdős #367. It does show why the generic collision independence result cannot be imported into a star and why the squareclass twists are actual arithmetic information, not a cosmetic choice.

## Exact replay (JS)

The full block-diagonal matrix construction has 16 factors, total dimension 34. The span of all entries has rank six untwisted, ten twisted. The unital noncommutative algebra generated by the displacement operators has dimensions 23 and 45, respectively (the indicated ordinary matrix multiplication, not Galois group multiplication). The code constructs the six or ten named matrices and independently calculates their closure; the line/plane ledger above is a short certificate which can be checked against the resulting block matrices. The Kummer squareclass formula derives the exact representation, not a finite Frobenius proxy.

```js
function build(twist=false){
let blocks=[];for(let mask=1;mask<16;mask++){let I=[1,2,3,4].filter((_,i)=>mask>>i&1);for(let deck=0;deck<2;deck++){let roots=deck?[0,...I]:I;if(roots.length<3)continue;let n=roots.length,dt=twist?mask<<6:0;
function diff(i,j){if(i===j)throw Error();if(i===0)return 1^diff(j,i);if(j===0)return i===4?3:0;if(i>j)return 1^diff(j,i);if(j===4)return 4;return i===1?(j===2?12:20):36}
let rd;if(n%2===0){let a=roots[n-1];roots=roots.slice(0,-1);rd=(i,j)=>dt^diff(roots[j],roots[i])^diff(a,roots.find((_,k)=>k!==i&&k!==j)); // root_i-root_j? x'_i-x'_j=c*(b_j-b_i), yes
}else rd=(i,j)=>dt^diff(roots[i],roots[j]);
n=roots.length;let d=n-1,B=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>i===j?Array.from({length:n},(_,k)=>k===i?0:rd(i,k)).reduce((a,b)=>a^b,0):rd(j,i)));
let M=B.map((r,i)=>r.map((_,j)=>B.reduce((a,row,k)=>k===i?a:a^row[j],0)));blocks.push({mask,deck,d,B,M});
}}
let offsets=[],size=0;for(let b of blocks){offsets.push(size);size+=b.d*b.d}const pack=(bfun)=>blocks.reduce((v,b,k)=>v|BigInt(bfun(b,k))<<BigInt(offsets[k]),0n);
let G=Array.from({length:twist?10:6},(_,i)=>pack(b=>b.M.flat().reduce((v,x,j)=>v|((x>>i&1)<<j),0)));
let id=pack(b=>Array.from({length:b.d},(_,i)=>1<<(i*(b.d+1))).reduce((a,b)=>a|b,0));
function mul(x,y){return pack((b,k)=>{let d=b.d,a=Number(x>>BigInt(offsets[k])&((1n<<BigInt(d*d))-1n)),c=Number(y>>BigInt(offsets[k])&((1n<<BigInt(d*d))-1n)),v=0;for(let i=0;i<d;i++)for(let j=0;j<d;j++){let z=0;for(let h=0;h<d;h++)z^=(a>>(i*d+h)&1)&(c>>(h*d+j)&1);v|=z<<(i*d+j)}return v})}
let basis=[],pivot=new Map(),words=[];function reduce(x){while(x){let p=x.toString(2).length-1;if(!pivot.has(p))break;x^=pivot.get(p)}return x}function add(x,w){let r=reduce(x);if(r){pivot.set(r.toString(2).length-1,r);basis.push(x);words.push(w)}}add(id,[]);for(let i=0;i<basis.length;i++)for(let j=0;j<G.length;j++)add(mul(basis[i],G[j]),[...words[i],j]);let projections=blocks.map((b,k)=>!reduce(pack((c,l)=>l===k?Array.from({length:c.d},(_,i)=>1<<(i*(c.d+1))).reduce((a,b)=>a|b,0):0)));
let diag=[];for(let b of blocks)for(let i=0;i<b.d;i++)diag.push(b.B[i][i]);let rank=(vals)=>{let S=[];for(let v of vals){for(let q of S)v=Math.min(v,v^q);if(v)S.push(v)}return S.length};return {blocks,rank:basis.length,projections,diagRank:rank(diag),fullRank:rank(blocks.flatMap(b=>b.B.flat())),G:G.map(String),offsets}
}
const R=build(false),T=build(true);if(R.rank!==23||T.rank!==45||R.fullRank!==6||T.fullRank!==10)throw Error("rank");
const get=(m,d)=>R.blocks.find(b=>b.mask===m&&b.deck===d),app=(b,k,x)=>b.M.reduce((s,row,i)=>s|((row.reduce((z,v,j)=>z^((x>>j&1)*(v>>k&1)),0))<<i),0);
let checks=0;for(let [m,d,x] of [[3,1,1],[5,1,1],[6,1,1],[11,0,3],[11,1,1],[13,0,3],[13,1,1],[14,0,3],[14,1,1]])for(let k=0;k<6;k++){if(![0,x].includes(app(get(m,d),k,x)))throw Error("line");checks++}
for(let [m,d,a,c,n,e,b,f] of [[7,0,1,2,7,1,3,2],[9,1,1,2,10,1,1,2],[12,1,1,2,15,1,1,14],[15,0,1,2,15,1,12,10]]){let u=[0,a,c,a^c],v=[0,b,f,b^f];for(let i=1;i<3;i++)for(let k=0;k<6;k++){if(app(get(n,e),k,v[i])!==v[u.indexOf(app(get(m,d),k,u[i]))])throw Error("intertwiner");checks++}}
return {checks,untwistedAlgebra:R.rank,twistedAlgebra:T.rank};
```

## Three historical mechanisms

- [Five omitted labels, fifteen Petersen edges as elliptic branch classes, and higher projective torsion delays](https://github.com/eliottcassidy2000/math/commit/14c0bbf8f127f4d343443f4b461dae0845686ab1): preserving a named two-torsion branch is a real linear operation, but arbitrary higher lifts are not automatic. The graphs above use actual half-displacement intertwiners, not the Petersen permutation alone.
- [Mazur two rails and the split local-versus-common torsion gate](https://github.com/eliottcassidy2000/math/commit/21e6c110a683a95a2901cf69121ce1840df0caca): distinguish a rational cyclic subgroup from a rational marked generator. Here the derivative-product condition tests a line, whereas the full signed branch differences price the entire 4-torsion field.
- [Pollock cancellation lines, fifteen Richelot kernels and named golden reduction](https://github.com/eliottcassidy2000/math/commit/c731d01ff7e69f86bb2fca626851bdd39a0879e8): the marked infinity identifies actual branch pairs. Here choosing a branch at infinity is an exact quartic-to-cubic transform before evaluating the Kummer coordinates; the field and invariant L depend on the real squareclass data, not the numerical fifteen.
