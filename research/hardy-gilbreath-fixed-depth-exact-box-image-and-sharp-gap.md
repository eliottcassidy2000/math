# Gilbreath parity boxes: exact outer-fold image, sharp holes, fixed-depth elimination

2026-12-22. Advances [Euclid's four-box residue arrangement](https://github.com/eliottcassidy2000/math/blob/81650811f406314cfb1323efdde6c03819a8bda4/research/euclid-gilbreath-four-box-third-row-exact-residue-arrangement.md) to every fixed difference depth, including a fifth-box exact screen. This is exact local independent parity-box geometry, not a prime-adjacency bound.

## Exact boundary elimination at arbitrary depth

Let A_0,...,A_d be finite nonempty integer intervals of step two, with fixed parity for each site. Write D for the absolute difference row operator. For parity interval I=[l,u]_2 and fixed integer c, the complete image under folding is the parity interval

    f_c(I)=[max((l-c) mod 2,l-c,c-u), max(u-c,c-l)]_2,

where mod2 is the nonnegative residue. The formula follows from the nearest point on the grid and farthest endpoint. Every intermediate distance occurs: adjacent inputs change the output by 0 or 2, and the output parity is fixed. The difference of two independent parity intervals followed by absolute value is similarly exact.

Fix the d-1 shared inner entries b=(a_1,...,a_(d-1)). Compute the left boundary interval L by starting with A_0 and folding successively at the first entries of b, Db,...,D^(d-2)b. Compute R symmetrically using A_d and reversed b. Then the complete conditional apex image is

    [max((L_lo-R_lo) mod 2,L_lo-R_hi,R_lo-L_hi),
     max(L_hi-R_lo,R_hi-L_lo)]_2.

Induction on the boundary triangle gives these folds. The left and right penultimate values depend on disjoint outer variables once the inner entries are fixed, hence the conditional image is exact, not just a hull. The general formula includes d=1 by using no inner variables. The full apex image is the union of these exact intervals over b. This is a practical O(d² product_(j=1)^(d-1)|A_j|) arithmetic algorithm for minimum and maximum, independent of the two exterior widths. It also keeps the full conditional support rather than filling impossible holes.

## Width-independent exact image for every fixed d

A stronger (possibly very large constant) algorithm eliminates the remaining integer variables entirely. Enumerate the sign choices at the d(d+1)/2 absolute differences. Each sign chamber is a bounded system of integer affine inequalities in x_j=(a_j-l_j)/2, and an affine equation for the output z. Include the output equation as two inequalities. The number of inequalities and sizes of their coefficients depend only on d, not on box endpoints.

Eliminate each x in turn, preserving z. On any fixed assignment u of the other variables (including z), a feasible integer x is an interval of integers. Its smallest value is the ceiling of one of the lower affine bounds (all x have their box bounds). Enumerate the finitely many inequalities with negative x coefficient, choosing its ceiling as x. For chosen bound x >= (b+c·u)/q, q>0, split EACH remaining integer variable into its q residues and substitute u=qv+r. The ceiling now equals the integer affine function c·v+ceil((b+c·r)/q). Substitute this x into every inequality. Retain the resulting system; union across choices and residue branches is exactly the original projection. Original constraints also ensure every remaining x variable retains finite lower/upper bounds after each substitution. Induction completes the elimination.

The survivors have one variable z (in a particular iterated residue chart) and linear inequalities, hence each is an integer interval in that chart, i.e. a finite arithmetic progression in the original output. Both the number of progressions and their step moduli are bounded by a function of d alone. The constants may be enormous; this is an exact width-independent arithmetic compiler, NOT an efficient practical implementation for high depth, and not a continuous-vertex approximation. It retains holes and includes membership, minima and maxima. For d=3, Euclid's tailored calculation is dramatically smaller. This section is an algorithmic proof, not a claim that this generic compiler was used for the numerical replay below.

## Exact worst gap and a sufficient no-holes threshold

The apex map satisfies the coordinate Lipschitz estimate

    |D^d(a)_0-D^d(a')_0| <= sum_j binom(d,j)|a_j-a'_j|.

This follows by triangle inequality and Pascal recursion. Let B be the largest binomial coefficient among nonconstant sites. Connectivity of the input box grid means that consecutive attained output values differ by at most 2B (if all sites fixed the image is a singleton). Indeed a grid path between a source below and above any hole crosses its entire gap in one coordinate step, whose output change is at most 2B. This bound is globally sharp: choose a_i=10·3^i and allow only the central coordinate j=floor(d/2) to increase by two. All comparisons remain positive in the right-minus-left orientation (the unperturbed r-th row is 10·3^i·2^r and the perturbation is at most 2·2^r). Thus the two outputs differ by exactly 2 binom(d,j). At d=4 the five positive boxes [10],[30],[90,92]_2,[270],[810] give {160,172}, not the entire parity interval. This shows why parity hulls can have exponentially growing holes with depth, even in a strictly monotone chamber.

A sufficiently wide exterior makes every hole disappear. Let m_i=(u_i-l_i)/2 (grid-step width), B_inner=max(1,binom(d,j) over nonconstant inner j). A fold of width m grid steps leaves at least floor(m/2) steps, regardless of target or parity; this is immediate from the nearest/farthest distances or the fact each output has at most two input preimages. Therefore the conditional apex interval above has at least

    floor((floor(m_0/2^(d-1)) + floor(m_d/2^(d-1)))/2)

grid steps. If this is >=B_inner-1, the full apex image is a single complete parity interval. For neighboring inner grid points both endpoints of the conditional image move by at most 2B_inner (compare identical exterior choices using the coordinate bound, then take extrema). Two intervals of length at least 2(B_inner-1) with endpoints moving by at most 2B_inner overlap or touch in the step-two grid. The inner grid is connected, so their union is contiguous. This threshold is sufficient, not asserted necessary. It depends only on depth and not on absolute heights. It suggests a dichotomy for an exact propagation scheme: persistently narrow exteriors can carry holes, but sufficiently wide faces can be safely compressed to parity intervals.

## Exact fourth-row screen and independent checks

For d=4, all 59,049 tuples of five parity boxes with endpoints 0..4 were checked against literal Cartesian enumeration. The exact outer-fold maximum strictly improves the minimum of all three older cut-and-rebox maxima (rebox after row 1, 2, or 3 and then optimize exactly) on 2,540 tuples. There are 234 full images with holes. A simple strict example is (0,0,[0,4]_2,0,0): all three cut-and-rebox maxima have minimum 4 but the exact apex is always 0. A hole example (0,0,0,[0,2]_2,4) has image {0,4}. Separate random replays: 1,050 small Cartesian instances through d=8, 1,050 wide-exterior interval unions meeting the sufficient no-holes condition, and sharp binomial examples at each depth 2..8. This is an exact independent-box screen; no 704-gap splice enlargement or prime bound is claimed.

Three old archive routes:
* [September Gilbreath excursion forest and universal edge traces](https://github.com/eliottcassidy2000/math/blob/ba0e6dec50d9ae9275d6c32f05bcf16974b8d5ea/05-knowledge/results/forest_20260926_gilbreath.md) retains sign schedules and dyadic Pascal transport; its piecewise-affine fixed-cylinder argument motivates the exact sign chambers. The present theorem is multi-parameter and integer-residue aware.
* [Mondrian rooted-tree 24-cell width transfer](https://github.com/eliottcassidy2000/math/blob/ba0e6dec50d9ae9275d6c32f05bcf16974b8d5ea/research/mondrian-24-cell-rooted-tree-width-transfer-62.md) uses exact affine region elimination, not merely pairwise rectangular bounds. Here ceiling and residue splitting add the integral restrictions absent in an ordinary real feasibility screen.
* [August THM-3756 odd-square Berggren ordinals](https://github.com/eliottcassidy2000/math/blob/ba0e6dec50d9ae9275d6c32f05bcf16974b8d5ea/01-canon/theorems/THM-3756-odd-square-ordinal-berggren-affine-descent.md) separates a full triangular cone from its realizable gcd-filtered carriers. The corresponding distinction here is the continuous sign chamber versus its parity lattice, and its image holes.

Replay A (five-box screen):
```js
const fold=(I,c)=>[Math.max((I[0]^c)&1,I[0]-c,c-I[1]),Math.max(I[1]-c,c-I[0])];
function row(a){return a.slice(1).map((x,i)=>Math.abs(x-a[i]))}
function apex(a){while(a.length>1)a=row(a);return a[0]}
function left(I,C){for(let a=C;a.length;a=row(a))I=fold(I,a[0]);return I}
function exact(Q){let A=Q[0],E=Q.at(-1),B=Q.slice(1,-1),x=[],lo=Infinity,hi=-1;function go(i){if(i===B.length){let L=left(A,x),R=left(E,x.slice().reverse()),p=(L[0]^R[0])&1;lo=Math.min(lo,Math.max(p,L[0]-R[1],R[0]-L[1]));hi=Math.max(hi,L[1]-R[0],R[1]-L[0]);return}for(let a=B[i][0];a<=B[i][1];a+=2){x.push(a);go(i+1);x.pop()}}go(0);return[lo,hi]}
function brute(Q){let a=[],z=new Set;function go(i){if(i===Q.length){z.add(apex(a.slice()));return}for(let x=Q[i][0];x<=Q[i][1];x+=2){a.push(x);go(i+1);a.pop()}}go(0);return[...z].sort((a,b)=>a-b)}
function marg(Q,r){for(let j=0;j<r;j++)Q=Q.slice(1).map((J,i)=>exact([Q[i],J]));return Q}
let I=[];for(let a=0;a<=4;a++)for(let b=a;b<=4;b+=2)I.push([a,b]);let n=0,improve=0,holes=0,maxgap=0,witness=null,sharp=null;for(let A of I)for(let B of I)for(let C of I)for(let D of I)for(let E of I){let Q=[A,B,C,D,E],z=exact(Q),P=brute(Q);if(z[0]!==P[0]||z[1]!==P.at(-1))throw Error("exact");let r1=marg(Q,1),r2=Q.slice(2).map((_,i)=>exact(Q.slice(i,i+3))),r3=Q.slice(3).map((_,i)=>exact(Q.slice(i,i+4)));let old=Math.min(exact(r1)[1],exact(r2)[1],exact(r3)[1]);if(z[1]<old){improve++;if(!witness||old-z[1]>witness.old-witness.new)witness={Q,old,new:z[1],P}}if(P.length!==(P.at(-1)-P[0])/2+1)holes++;for(let i=1;i<P.length;i++)if(P[i]-P[i-1]>maxgap){maxgap=P[i]-P[i-1];sharp={Q,P}}n++}text({n,improve,holes,maxgap,witness,sharp})
```
Replay B (all-depth sampled gaps and wide faces):
```js
const fold=(I,c)=>[Math.max((I[0]^c)&1,I[0]-c,c-I[1]),Math.max(I[1]-c,c-I[0])];
function row(a){return a.slice(1).map((x,i)=>Math.abs(x-a[i]))}
function apex(a){while(a.length>1)a=row(a);return a[0]}
function left(I,C){for(let a=C;a.length;a=row(a))I=fold(I,a[0]);return I}
function exact(Q){let A=Q[0],E=Q.at(-1),B=Q.slice(1,-1),x=[],lo=Infinity,hi=-1;function go(i){if(i===B.length){let L=left(A,x),R=left(E,x.slice().reverse()),p=(L[0]^R[0])&1;lo=Math.min(lo,Math.max(p,L[0]-R[1],R[0]-L[1]));hi=Math.max(hi,L[1]-R[0],R[1]-L[0]);return}for(let a=B[i][0];a<=B[i][1];a+=2){x.push(a);go(i+1);x.pop()}}go(0);return[lo,hi]}
function brute(Q){let a=[],z=new Set;function go(i){if(i===Q.length){z.add(apex(a.slice()));return}for(let x=Q[i][0];x<=Q[i][1];x+=2){a.push(x);go(i+1);a.pop()}}go(0);return[...z].sort((a,b)=>a-b)}
function marg(Q,r){for(let j=0;j<r;j++)Q=Q.slice(1).map((J,i)=>exact([Q[i],J]));return Q}
let seed=4527;function rng(n){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return(seed>>>0)%n}
function choose(n,k){let z=1;for(let i=1;i<=k;i++)z=z*(n-i+1)/i;return z}
function conditional(Q){let A=Q[0],E=Q.at(-1),B=Q.slice(1,-1),x=[],I=[];function go(i){if(i===B.length){let L=left(A,x),R=left(E,x.slice().reverse()),p=(L[0]^R[0])&1;I.push([Math.max(p,L[0]-R[1],R[0]-L[1]),Math.max(L[1]-R[0],R[1]-L[0])]);return}for(let a=B[i][0];a<=B[i][1];a+=2){x.push(a);go(i+1);x.pop()}}go(0);return I.sort((a,b)=>a[0]-b[0])}
let randChecks=0,wideChecks=0,sharp=[];for(let d=2;d<=8;d++){let B=choose(d,Math.floor(d/2));let j=Math.floor(d/2),Q=Array.from({length:d+1},(_,i)=>[10*3**i,10*3**i+2*+(i===j)]),p=brute(Q);if(p.length!==2||p[1]-p[0]!==2*B)throw Error('sharp');sharp.push({d,p});for(let z=0;z<150;z++){let Q=Array.from({length:d+1},()=>{let x=rng(15);return[x,x+2*rng(3)]}),P=brute(Q);let h=exact(Q);if(h[0]!==P[0]||h[1]!==P.at(-1)||P.some((x,i)=>i&&x-P[i-1]>2*B))throw Error('random');randChecks++;let w=2**(d-1)*(B-1),c=rng(9);Q[0]=[c,c+2*w];c=rng(9);Q[d]=[c,c+2*w];let I=conditional(Q),hi=I[0][1];for(let j=1;j<I.length;j++){if(I[j][0]>hi+2)throw Error('hole');hi=Math.max(hi,I[j][1])}wideChecks++}}
text({randChecks,wideChecks,sharp})
```

Next: replace selected narrow-box joins by their exact union of parity intervals, and only compress those meeting the certified wide-face condition. An analytic constraint tying those cells to consecutive actual primes is still required for Gilbreath.
