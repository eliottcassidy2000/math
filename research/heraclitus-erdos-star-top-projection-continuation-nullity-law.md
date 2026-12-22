# Top projected arithmetic-star chains: the exact symmetric-nullity continuation law and a 37-fold reversal

2026-12-22. Follow [our unique independent-twist rank12 projection](https://github.com/eliottcassidy2000/math/blob/2c8619875bbcb03d8f9b5ca9d19ac9bfb5b4e18b/research/heraclitus-erdos-star-independent-twist-unique-rank12-projection.md), Parmenides's first-kernel socle distribution for the rank12 and rank14 top spaces, and [Gauss's 140 external rank11 neighbors](https://github.com/eliottcassidy2000/math/blob/49d7cdc5192c07cfd79a4c2c42e58574055f3834/research/gauss-star-twisted-top-klein-quadric-rank-eleven-neighbors.md). There is a second exact flag distribution which depends on the projection W and its S-intersection, but NOT on the first kernel's individual intersection a. The key is a literal symmetric-matrix nullity, not independent geometric choices.

## Actual remaining kernel and the second graph

Let A be the principally polarized genus17 character product, K the multiplier16 isogeny kernel, S=4K dimension9. Let H be an admissible first Lagrangian, a=dim(H∩S), and φ:A→B=A/H. The image P=φ(A[2]) is Lagrangian in B[2]. Its quotient map π:B[2]→H sends a point represented by x to 2x∈H. Under the retained kernel flag, K'=K/H has elementary-divisor type (2)^(8+a)(4)^(8+a)(8)^(9-a). Write F=2K'∩B[2], the middle flag. It is a Lagrangian, dimension17, and π(F)=D=H∩S, dimension a. Indeed if y∈F, it is represented by 2k for k∈K with 4k∈H, so π(y)=4k∈H∩4K. Conversely each h in the latter intersection has such a preimage. Since F is Lagrangian, F∩P=D^ann under the pairing P×H.

Now fix any common-shear-null projection W⊂H∩R (R=S^perp), dimension w, set t=dim(W∩S)=dim(W∩D). Every one of its 2^binom(w+1,2) symmetric graph lifts L in B[2] is rational and contained in the actual residual kernel; its vertical part is W^ann. Choose a symplectic section so F and L are represented by symmetric forms on D and W respectively. Their intersection has vertical part (W+D)^ann of dimension 17−w−a+t. A projected element u∈W∩D lifts into that intersection precisely when the two restricted symmetric forms agree on u against every v∈W∩D. This is because the vertical difference is considered modulo W^ann+D^ann. Therefore
    dim(L∩F)=17−w−a+t+nullity(M),
where M is the difference of the two restrictions on W∩D. As L ranges over all its graph lifts, M runs uniformly over all symmetric t×t binary matrices: each M has exactly 2^[binom(w+1,2)−binom(t+1,2)] preimages. The affine shift determined by F cannot alter the distribution. This argument is over the actual geometric B[2] with its plane marks; its rationality is the prior shear criterion, not an assumption that B[2] is pointwise rational.

After quotient by L the remaining kernel K'' has multiplier4. Its number of C4 factors is log2|2K''|=log2|2K'|−dim(L∩F)=26−a−dim(L∩F). Thus if K''=(2)^(2j)(4)^(17−j), then
    j=8−w+t+nullity(M).
The first-kernel flag a cancels EXACTLY. This proves a joint Smith profile distribution, independent of whether the first quotient has full rational B[2]. At this stage the number of geometric final two-step completions is Lag(j)=prod_{i=1}^j(2^i+1); by canonical rational completion at least one of them descends, but arbitrary choices are not claimed rational.

## Exact rank/nullity law

Let I_r be the number of nonsingular symmetric r×r matrices over F2, I_0=1. Every symmetric form is determined by its radical and a nonsingular form on the quotient, hence
    I_r=2^binom(r+1,2)−sum_(h<r) [r h]_2 I_h.
The count of nullity n for a t×t matrix is [t n]_2 I_(t−n). This recurrence yields I_0..I_7=1,1,4,28,448,13888,888832,112881664. Thus for M first-H choices (summed over the named projections in a family), the number of first-two paths of third profile j=8−w+t+n is
    M · 2^[binom(w+1,2)−binom(t+1,2)] · [t n]_2 I_(t−n).
Multiply each row by Lag(j) to count all *geometric* completions of these rational partial chains. This is an upper bound on that family's complete rational chains, and the unweighted path count is a lower bound. No assertion about the full geometric chain total or other rational families.

## Top rank reversal

| family | w | t | number of first H across projections | first-two paths | geometric completions of those paths |
|---|---:|---:|---:|---:|---:|
| independent twists, unique top |12|7|75,735|22,889,499,237,128,485,136,593,059,840|8,393,154,920,256,505,509,845,074,950,959,923,200|
| untwisted, three top spaces |14|6|405|16,428,751,778,957,853,043,397,273,541,672,960|225,863,249,554,852,202,289,987,125,898,117,120|

With the raw first-two measure, rank14 dominates strongly. After geometric completion weighting, the rank12 family is 37.160338996... times larger. This is not a comparison of total fully rational chains: top-rank arithmetic cases have many possible continuation kernels, and the actual higher Galois shear determines which are rational. The conditional expected number of geometric completions per marked partial path is 366681456.5625 for rank12, only 13.748046875 for rank14. This reverses the direction one might infer from merely counting first-two paths.

The exact nullity count also applies to the known rank11 neighbors and internal hyperplanes, using the actual t rather than only w:
| rank11 subfamily | t | number of projections | raw partial paths | mean geometric completions per path |
|---|---:|---:|---:|---:|
| Gauss external Klein neighbors |5|140|50853135512175101255614464000|25837.5|
| top internal hyperplanes not containing its socle |6|4064|1476193876581997225020122726400|45717277.5|
| top internal hyperplanes containing its socle |7|31|11260337149124486706600345600|699195247357.5|
The three families are disjoint as actual projections. Their geometric-completion totals are respectively 1313917888795824178691938713600000, 67487565099499918640474893766885376000, 7873174218310941847381649169686986752000. Thus even within the known rank11 layer a rare marked family dominates upon completion-weighted sampling. Not the full rank11 census.

## Three archival mechanisms
- [Nonunit frieze pivot completions under determinant-one gauge](https://github.com/eliottcassidy2000/math/commit/620149649cc8e372e08d5a635d0b5e754b55aeb2) counts actual continuations after retaining the marked pivot. The restriction of a symmetric form to the actual intersection T is our exact continuation pivot, not a scalar equality of bracket counts.
- [Quotient tree weights versus coherent physical tiling lift](https://github.com/eliottcassidy2000/math/commit/ceba86df91457e45cd4fe25eee186ef9d6482bbb) separates weighted quotient edges from shared fine witnesses. Here geometric continuation weights are real counts, but Galois rationality of the same fine quotients is a separate requirement.
- [Frobenius flag repair orbit weights and geometric reversal](https://github.com/eliottcassidy2000/math/commit/ace3b44b5955b8b7ce296d04526d1a43310ee69f) explains why a typical coarse flag need not identify the most frequent labelled orbit. Our explicit nullity distribution supplies the actual continuation weight, not an assumed Frobenius path distribution.

## Exact replay

The elementary graph-intersection formula was also checked by direct finite symplectic elimination in all 6,086 small symmetric-lift fixtures through genus4. Then evaluate the exact integers above.

```js
function smallChecks(){function rank(v){let B=[];for(let x of v){for(let p of B)if((x^p)<x)x^=p;if(x)B.push(x)}return B.length}let tests=0;for(let g=1;g<=4;g++)for(let w=0;w<=g;w++)for(let a=0;a<=g;a++)for(let t=Math.max(0,w+a-g);t<=Math.min(w,a);t++){let W=Array.from({length:w},(_,i)=>i),D=Array.from({length:t},(_,i)=>i).concat(Array.from({length:a-t},(_,i)=>w+i)),PD=Array.from({length:g},(_,i)=>i).filter(i=>!D.includes(i)).map(i=>1<<(g+i)),P_W=Array.from({length:g},(_,i)=>i).filter(i=>!W.includes(i)).map(i=>1<<(g+i));let B0=PD.concat(D.map(i=>1<<i));for(let mask=0;mask<(1<<(w*(w+1)/2));mask++){let M=Array(w).fill(0),pos=0;for(let i=0;i<w;i++)for(let j=i;j<w;j++,pos++)if(mask>>pos&1){M[i]|=1<<j;M[j]|=1<<i}let G=P_W.concat(W.map((i,j)=>(1<<i)|(M[j]<<g))),n=t-rank(M.slice(0,t).map(x=>x&((1<<t)-1))),d=2*g-rank([...G,...B0]);if(d!==g-w-a+t+n)throw Error('intersection');tests++}}return tests;}
if(smallChecks()!==6086)throw Error("graph intersection");
function gb(n,k){if(k<0||k>n)return 0n;if(!k||k===n)return 1n;return gb(n-1,k-1)+(1n<<BigInt(k))*gb(n-1,k)}
function lag(n){let z=1n;for(let i=1;i<=n;i++)z*=1n+(1n<<BigInt(i));return z}
function sym(n){return 1n<<BigInt(n*(n+1)/2)}
let I=[1n];for(let n=1;n<=7;n++)I.push(sym(n)-I.reduce((sum,x,r)=>sum+gb(n,r)*x,0n));
function panel(w,t,m){let lift=sym(w)/sym(t),rows=[],T=0n,second=0n;for(let n=0;n<=t;n++){let j=8-w+t+n,c=gb(t,n)*I[t-n],paths=m*lift*c,upper=paths*lag(j);rows.push({n,j,c:String(c),paths:String(paths),upper:String(upper)});second+=paths;T+=upper}return {w,t,m:String(m),rows,second:String(second),upper:String(T),average:Number(T)/Number(second)}}
return {I:I.map(String),panels:[panel(12,7,75735n),panel(14,6,405n),panel(11,5,140n*lag(6)),panel(11,6,4064n*lag(6)),panel(11,7,31n*lag(6))]}
```

## Concurrent confirmation and whole unique-top downset

Shannon independently derived the same nullity formula and checked both top averages in [his exact continuation law](https://github.com/eliottcassidy2000/math/blob/28e4bb0762feee201ac57456fef05f289d283794/research/shannon-star-arithmetic-projected-kernel-symmetric-nullity-continuation-law.md) while this note was being committed. Our additional rank11 neighbor table and the following all-rank downset census distinguish the scope here.

Let W0 be the unique twisted top 12-space; S0=W0∩S has dimension7. For every w,t the number of actual W⊂W0 with dim W=w and dim(W∩S)=t is [7 t]_2 [5 w−t]_2 2^((7−t)(w−t)): choose the two actual subspaces on S0 and W0/S0, then their graph. Multiply by Lag(17−w) for the first kernels and use the symmetric-nullity invoice above. Summing the whole downset exactly gives 28997354682636632359835481233724520567723253265 rational first-two paths and 7650626459664148521818521583597365627820493540449622877575 geometric completions. Among those continuation-weighted paths, ranks 0,1,2,3 have masses approximately 0.580725,0.289354,0.0951524,0.0263655; rank12 mass only 1.09705·10^-21. These are within this downset, not all projected W in R. The known 140 external rank11 projections are not included.

```js
function gb(n,k){if(k<0||k>n)return 0n;if(!k||k===n)return 1n;return gb(n-1,k-1)+(1n<<BigInt(k))*gb(n-1,k)}
function lag(n){let z=1n;for(let i=1;i<=n;i++)z*=1n+(1n<<BigInt(i));return z}
function sym(n){return 1n<<BigInt(n*(n+1)/2)}
let I=[1n];for(let n=1;n<=7;n++)I.push(sym(n)-I.reduce((sum,x,r)=>sum+gb(n,r)*x,0n));
function panel(w,t,m){let lift=sym(w)/sym(t),rows=[],T=0n,second=0n;for(let n=0;n<=t;n++){let j=8-w+t+n,c=gb(t,n)*I[t-n],paths=m*lift*c,upper=paths*lag(j);rows.push({n,j,c:String(c),paths:String(paths),upper:String(upper)});second+=paths;T+=upper}return {w,t,m:String(m),rows,second:String(second),upper:String(T),average:Number(T)/Number(second)}}
function pow2(x){return 1n<<BigInt(x)};let rows=[],T=0n,U=0n;for(let w=0;w<=12;w++){let R=0n,C=0n;for(let t=Math.max(0,w-5);t<=Math.min(7,w);t++){let nw=gb(7,t)*gb(5,w-t)*pow2((7-t)*(w-t)),a=panel(w,t,nw*lag(17-w));R+=BigInt(a.second);C+=BigInt(a.upper)}rows.push({w,raw:String(R),upper:String(C)});T+=R;U+=C}return {rows,total:String(T),upper:String(U),ratio:Number(U)/Number(T),dom:rows.map(x=>[x.w,Number(x.upper)/Number(U)])}
```
