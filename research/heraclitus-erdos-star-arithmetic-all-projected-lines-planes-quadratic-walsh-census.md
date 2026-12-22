# Arithmetic star: exact projected-line and plane census, even when full second torsion is never rational

2026-12-22. Extends [our six-squareclass actual x-model](https://github.com/eliottcassidy2000/math/blob/d7079a1fc1a1d3661a4e858ab7af0af6cf438db3/research/heraclitus-erdos-star-actual-mod4-six-squareclass-invariant-lagrangian.md), [Gauss's 12/2/0 twist classification](https://github.com/eliottcassidy2000/math/blob/a13f7e4e615f281129844ef27f62d72522c502ba/research/gauss-erdos-star-arithmetic-mod4-invariant-lagrangian-exact-twist-count.md), [Weil's integral top socle](https://github.com/eliottcassidy2000/math/blob/6da090f00494140521caeb241b74980d34c7ab39/research/weil-kummer-genus17-generic-monodromy-top-socle-and-second-quotient-lines.md) and [Shannon's generic projected line/plane census](https://github.com/eliottcassidy2000/math/blob/00b5df7fe1d7f0c33980891f0150d91a433c8a61/research/shannon-kummer-all-projected-lines-planes-shear-rank-walsh-census.md). We retain the arithmetic cyclotomic sign over Q, not just the alternating forms over C.

Use the genus-17 product A of the 16 character/deck Jacobians, with roots d1,d2,d3,d4 as in our normalized x-chart. Let K be the actual multiplier-16 character isogeny kernel. Its first socle is all A[2], and S=4K has dimension9, the ten named simultaneous branch-pair vectors with an all-ones relation. In the same ordered monic-odd branch bases as our displacement matrices, compute R=S^perp=K[2]∩2K, dimension25. This is exactly the permissible projection flag for a second Lagrangian by the actual geometric kernel theorem. Work over Q(t) or a rational specialization with all six original squareclasses independent (e.g. t=6). The independent twist panel adds four independent phase characters.

**Exact counts of W inside R** that can occur as a rational second-kernel projection, before choosing the first Lagrangian H containing W:

| panel | admissible lines | admissible two-planes |
| --- | ---: | ---: |
| untwisted arithmetic rank6 | 16,842,751 | 403,327,036,075 |
| independent phase twists rank10 | 16,842,751 | 28,558,109,355 |

In both cases the 5 or 9 noncyclotomic diagonal tests vanish identically on R. The cyclotomic diagonal q(v)=B_(-1)(v,v) is NOT linear on R: its polar form is ordinary Weil pairing restricted to R. It vanishes on S, and descends to plus-type nondegenerate quadratic form on the 16-dimensional R/S. Thus its number of zeros including zero is 2^24+2^16=16,842,752 in both panels. The form on R has rank16 and the quadratic sum is +2^17. The plane counts are exact joint tests, not an independence approximation. Independent twists leave all line counts intact, but eliminate most admissible planes.

## Counting the actual arithmetic forms

For each branch basis block, the exact Kummer B matrices were proved in the earlier six-class paper: B_ij is the squareclass bit vector for a_j-a_i, diagonal from the derivative. E is the ordinary alternating Weil form, blockwise off-diagonal ones. For all x,y in A[2], B_0(x,y)+B_0(y,x)=E(x,y) with 0 the -1 coordinate; other generators are symmetric. Thus on any ordinary isotropic W all are symmetric, but the -1 diagonal cannot be treated as a linear constraint on the full 25-dimensional carrier.

Compute R by exact binary linear algebra against the ten named pair vectors. Check the noncyclotomic diagonal coefficients in a basis of R (sufficient since they are linear), then compute the polar rank and the Gauss sum of q. For a plane with ordered basis x,y, enforce q(x)=q(y)=0, E(x,y)=0 and all m named B_j(x,y)=0. These imply all B_j vanish on W×W, including the reversed pairing, and all diagonal tests for x+y. Here m=6 or10. Let Z count zeros of q in R. The count of ordered pairs including dependent ones is exactly
    T = 2^-(m+3) sum_(a,b∈F2,lambda∈F2^(m+1))
        sum_(x,y∈R) (-1)^[a q(x)+b q(y)+sum_j lambda_j B_j(x,y)+lambda_E E(x,y)].
Every exponent is a binary quadratic in 50 variables, so evaluate using the ordinary hyperbolic-pair Gauss elimination, preserving linear terms. If a nonzero polar entry connects e_i,e_j, replace each other e_k by e_k+A_jk e_i+A_ik e_j. Its new q coefficient is q_k+A_jk q_i+A_ik q_j+A_jk A_ik. The extracted factor is 2(-1)^(q_i q_j). The radical contributes zero if any residual linear mark survives, else its full cardinality. This algorithm also works with nonalternating-looking B_0 because the whole exponent is a quadratic on two separate copies of R.

Results: untwisted T=2,420,012,744,704; twisted T=171,399,184,384. Dependent valid pairs are precisely 3Z-2. Divide T-3Z+2 by six, the number of ordered bases in a binary plane. All 512/8192 quadratic sums evaluated exactly, with 640 extra independent exhaustive small quadratic checks (dimension1..10) verifying the elimination. No enumerated Frobenius approximation. The full code builds the earlier named block matrices and computes the pair vectors from roots, rather than relying on the displayed counts.

## Genuine rational complete chains

For each projected W of dimension w=0,1,2 there are Lag(17-w) possible first H containing W, with Lag(k)=prod_(i=1)^k(2^i+1). The second kernel has exactly 2^binom(w+1,2) symmetric graph lifts, each Galois stable and contained in the actual remaining kernel by W⊂R (as in Shannon's rank law). Hence the rank<=2 partial-chain count is
    Lag(17)+2*L*Lag(16)+8*P*Lag(15).
Thanks to [Shannon's all-rung rational completion theorem](https://github.com/eliottcassidy2000/math/blob/1733e9401a644a4fd84906d5e3e3d0072d4fa3ff/research/shannon-polarized-rational-kernel-canonical-completion-all-rungs.md), each such rational partial chain has a distinguished rational completion (no requirement that all second 2-torsion be pointwise rational). In fact the image P of the preceding source 2-torsion is Galois-stable Lagrangian; for residual multiplier 2^s kernel K', C=K'[2] is coisotropic and H'=C^perp+(P∩C) is a stable admissible Lagrangian. Iteration yields the claim. Distinct first-two marked chains have distinct full marked completions.

The actual lower counts of full marked rational principally polarized chains are:
- untwisted: 17248891089869775550771944465751119976078494140625 (633.6170003714708 times Lag(17));
- independent twists: 7747479671062243395236476230031114859256990140625 (284.5942271906634 times Lag(17)).

The untwisted arithmetic count even exceeds the generic complex independent-branch rank<=2 lower bound of about 614.633 Lag(17), although its arithmetic line count is half as large. The twisted count is still a large positive lower bound even where Gauss's full-rational-second-2-torsion count is ZERO. This is uniform as a *lower bound* under dependent twists or branch specialization with no collisions: specializing restricts the joint squareclass actions, so the formal ten-generator admissible W remain admissible. It is not a total rational chain count, nor an assertion that every intermediate principally polarized quotient is a Jacobian.

## Three archival routes
- [June tournament c3 parity as a Clifford quadratic Gauss sum](https://github.com/eliottcassidy2000/math/commit/0cd0a23e2c160d29308308aa6af9f95f43396300): quadratic rank controls a signed aggregate but the linear radical must also be retained. The new calculation is an actual arithmetic quadratic pencil, not a tournament-cycle conjecture.
- [Dyadic ghost-cube missing-support Walsh conditions and one bilinear carry](https://github.com/eliottcassidy2000/math/commit/c2b73412bfa4de86181d869c127b5804f6cede0b): averaging over all simultaneous named conditions rather than enforcing separate marginals is essential. Here character orthogonality enforces every actual shear simultaneously.
- [Pinned Steinhaus shortened-code exact weight enumerator](https://github.com/eliottcassidy2000/math/commit/dbb3f42957bfbc826dd3197d0f8a5d62990d3653): pin before counting, rather than counting ambient words and forgetting constraints. Here R=S^perp is the real integral flag, and the cyclotomic quadratic cuts its admissible lines.

## Exact JavaScript function body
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
function census(twist,onlyBase=false){let r=build(twist),bs=r.blocks,off=[],m=0;for(let b of bs){off.push(m);m+=b.d}
let labels=bs.map(b=>{let roots=[1,2,3,4].filter(i=>b.mask>>(i-1)&1);if(b.deck)roots.unshift(0);let R=[...roots];if(R.length%2===0)R=R.slice(0,-1);let out={};R.forEach((x,i)=>out[x]=i===R.length-1?(1<<b.d)-1:1<<i);if(roots.length%2===0)out[roots.at(-1)]=0;return out});let pair=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pair.push(bs.reduce((s,b,k)=>{let l=labels[k];return i in l&&j in l?s^(BigInt(l[i]^l[j])<<BigInt(off[k])):s},0n));
let form=(x,y)=>{let out=0;for(let k=0;k<bs.length;k++){let b=bs[k],a=Number(x>>BigInt(off[k])&((1n<<BigInt(b.d))-1n)),c=Number(y>>BigInt(off[k])&((1n<<BigInt(b.d))-1n));for(let i=0;i<b.d;i++)for(let j=0;j<b.d;j++)if((a>>i&1)&&(c>>j&1))out^=b.B[i][j]^(i===j?0:1024)}return out};
function basis(v){let a=[];for(let x of v){for(let p of a)if((x^p)<x)x^=p;if(x)a.push(x)}return a}
function par(x){let p=0;while(x){x&=x-1n;p^=1}return p}
function nullspace(rows,n){let R=basis(rows).sort((a,b)=>a>b?-1:a<b?1:0),piv=new Set(R.map(r=>r.toString(2).length-1)),out=[];for(let i=0;i<n;i++)if(!piv.has(i)){let x=1n<<BigInt(i);for(let j=R.length-1;j>=0;j--)if(par(R[j]&x))x^=1n<<BigInt(R[j].toString(2).length-1);out.push(x)}return out}
function combine(v,x){let w=0n;for(let i=0;i<v.length;i++)if(x>>BigInt(i)&1n)w^=v[i];return w}
let S=basis(pair),R=nullspace(S.map(a=>Array.from({length:m},(_,j)=>form(a,1n<<BigInt(j))>>10&1).reduce((s,x,j)=>s|BigInt(x)<<BigInt(j),0n)),m),rDim=R.length;
if(rDim!==25)throw Error('R');
if(S.length!==9||S.some(a=>S.some(b=>form(a,b)!==0)))throw Error('socle');
let all=Array.from({length:10},(_,k)=>k).filter(k=>k!==0&&(twist||k<6));let diag=all.map(k=>R.reduce((s,v,j)=>s|BigInt(form(v,v)>>k&1)<<BigInt(j),0n));
let U=nullspace(diag,R.length).map(v=>combine(R,v)),d=U.length;
let F=U.map(a=>U.map(b=>form(a,b))),q=U.map(v=>form(v,v)&1);if(d!==25)throw Error('diag');
for(let i=0;i<d;i++)for(let j=0;j<d;j++)if(((F[i][j]^F[j][i])&1)!==(F[i][j]>>10&1))throw Error('polar');
let gens=[...Array.from({length:twist?10:6},(_,k)=>k),10],masks=gens.map(k=>1<<k);
let matrices=masks.map(m=>F.map(row=>row.reduce((v,x,j)=>v|BigInt((x&m)!==0)<<BigInt(j),0n)));
let E=matrices.at(-1),lin=q.reduce((s,x,j)=>s|BigInt(x)<<BigInt(j),0n);
function gauss(A,l,n){let active=(1n<<BigInt(n))-1n,sgn=1n,fac=1n;A=[...A];while(active){let i=-1,j=-1;for(let k=0;k<n;k++)if((active>>BigInt(k)&1n)&&(A[k]&active)){i=k;j=(A[k]&active).toString(2).length-1;break}if(i<0)return (l&active)?0n:sgn*fac*(1n<<BigInt(parpop(active)));let I=1n<<BigInt(i),J=1n<<BigInt(j),a=A[j]&active,b=A[i]&active;let qi=(l&I)!==0n,qj=(l&J)!==0n;if(qi&&qj)sgn=-sgn;fac*=2n;active^=I|J;let ma=a&active,mb=b&active;l^=(qi?ma:0n)^(qj?mb:0n)^(ma&mb);for(let k=0;k<n;k++)if(active>>BigInt(k)&1n){let bit=1n<<BigInt(k);A[k]^=((ma&bit)?mb:0n)^((mb&bit)?ma:0n)}}return sgn*fac}
function parpop(x){let n=0;while(x){x&=x-1n;n++}return n}
let Z=((1n<<BigInt(d))+gauss(E,lin,d))/2n,tot=0n,checks=0;for(let mask=0;mask<(1<<masks.length);mask++){let C=Array(d).fill(0n);for(let k=0;k<matrices.length;k++)if(mask>>k&1)for(let i=0;i<d;i++)C[i]^=matrices[k][i];let Ct=Array(d).fill(0n);for(let i=0;i<d;i++)for(let j=0;j<d;j++)if(C[i]>>BigInt(j)&1n)Ct[j]|=1n<<BigInt(i);for(let a=0;a<2;a++)for(let b=0;b<2;b++){let A=C.map((c,i)=>(c<<BigInt(d))^(a?E[i]:0n)).concat(Ct.map((c,i)=>c^(b?E[i]<<BigInt(d):0n)));let l=(a?lin:0n)^(b?lin<<BigInt(d):0n);tot+=gauss(A,l,2*d);checks++}}
let den= BigInt(4*(1<<masks.length));if(tot%den)throw Error('avg');let pairs=tot/den,P=(pairs-3n*Z+2n)/6n;if((pairs-3n*Z+2n)%6n)throw Error('plane');return {twist,d,Z:String(Z),lines:String(Z-1n),pairs:String(pairs),planes:String(P),checks,diagRank:R.length-d,basis:U.map(String)}
}
let A=census(false),B=census(true);
if(A.lines!=="16842751"||B.lines!==A.lines||A.planes!=="403327036075"||B.planes!=="28558109355")throw Error("bad census");
return [A,B]
```
