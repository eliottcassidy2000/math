# Sharp residual physical-weight variance in the saturated XOR compiler

2026-12-22 · weil. This takes [Neményi's near-uniform full physical tape](https://github.com/eliottcassidy2000/math/blob/7aca41cf5f985128069c0d4a0908e715234c5336/research/nemenyi-davenport-linear-rank-small-bias-physical-support.md) and asks what EXACTly cannot be flattened, even with unlimited added gates. It is a different question from asymptotically optimal rank, Shannon's graph weight enumerator, or the third-digit read budget. The original Davenport counterexample is not a numbered Erdős solution.

## Exact theorem

Start with four repeated copies of each of m>=2 independent C4 unit generators; append any number of Hardy/Neményi 12-position four-coordinate XOR grafts. Allow distinct physical ports whose linear forms coincide or are zero. Let N=2^m-1. Index each mask by x in F2^m; write W(x) for its literal number of chosen physical slots. Over the uniformly chosen **nonzero** masks the smallest possible variance over all such compilers is

    V_min = (N+1)/(4N) * [ m+9 - (m+3)^2/N ].

It grows as m/4+9/4+o(1). Every m attains it at arbitrarily large gate counts (no assertion of rank optimality). In particular physical equidistance is impossible. The attaining weight law is

    W(x) = 3L*2^(m-1) + wt(x) + 3*(wt(x) mod 2), x != 0

for a sufficiently large even L. All 2^m-1 masks are minimal and pairwise intersect in this construction, because every nonzero covector is physically present. The unnormalized range is m for even m and m+1 for odd m, independent of how large L grows.

## 1. The exact arithmetic incidence lattice

Let c_a count physical read form a !=0, including repetitions, excluding permanently zero forms. The systematic start contributes 4 on each coordinate vector e_i. Each gate contributes three occurrences each of 0,a,b,a+b, by the literal 14-slot seed masks 0,3854,12494,16320 and deletion of ports9,7. Thus

    c_a = 4*[a is a basis vector] + 3 n_a,
    XOR over all a with odd n_a = 0.

The latter is the vector sum of triples a+b+(a+b), and remains true for degenerate gates. In fact the allowed integer *differences* of incidence vectors have precisely this syndrome obstruction. A genuine gate is a projective line {a,b,a+b}; a repeated-form gate contributes 2e_a (here e_a means coordinate indicator indexed by a). Given any integral target n with zero XOR, subtract genuine line vectors modulo two: reduce a composite binary label v using {v,lowbit(v),v XOR lowbit(v)}, in descending Hamming weight. No basis labels can remain odd, by the syndrome. The remaining vector is even and can be corrected by 2e_a.

More precisely, the genuine-line-only signed lattice is the kernel of (sum n mod3, XOR odd labels), for m>=3, index 3*2^m. The necessity is immediate. For sufficiency, the same parity reduction leaves an even vector whose sum is divisible by6. The difference of the line pairs {a,c,a+c},{a,b+c,a+b+c} and {b,c,b+c},{b,a+c,a+b+c} is 2(e_a-e_b), choosing c independent of a,b. Twice any fixed line fixes the total, then these differences fix every coordinate. This gives Smith factors 1 (N-m), 2 (m-1), 6 (one) for the genuine-line matrix. With degenerate gates included the factors are 1 (N-m), 2 (m). The signed lattice alone is not a physical sequence: first make every form by XOR-ing a basis vector with a smaller word, and then add an even constant to all desired n_a until the parity-correcting genuine lines and residual repeated-form gates can be performed with nonnegative counts. Each input has at least two distinct physical copies (four initially, three on a newly constructed form). No old column becomes zero.

## 2. Parseval and exact optimization

Let C=sum c_a. Since W(x)=(C-sum c_a*(-1)^(a dot x))/2, Walsh orthogonality gives, conditional on x != 0,

    Var W = (N+1)/(4N) * [sum c_a^2 - C^2/N].

The bracket is min over real u of sum (c_a-u)^2. A uniform shift by a multiple of 3 preserves the congruences, the XOR constraint (the sum of all nonzero labels is zero for m>=2), and the bracket. For the lower bound take u in [-1.5,1.5], ignoring nonnegativity and actual gate order.

Nonbasis entries are multiples of 3. Basis entries are 1 mod3. For u in [-1.5,-.5], the pointwise nearest entries are 0 off the basis and -2 on it; this already satisfies the XOR syndrome. For u in [-.5,1.5], they are 0 off basis and 1 on basis. In this nearest bank the XOR syndrome is s=e_1+...+e_m, which is nonbasis. (Either endpoint tie is harmless.)
To repair it, either change the parity of some nonbasis coefficient divided by 3, costing at least 9-6|u|, attained by replacing c_s=0 by +3 or -3 according to the sign of u; or change all m basis coefficients, since their labels are independent and sum to s. The cheapest basis change is from 1 to -2 or 4. Even changes and further changes cannot reduce the independent squared loss. Therefore globally it suffices to compare the four centered candidates: basis all -2, basis all 4, basis all 1 and c_s=+3, basis all 1 and c_s=-3. Their bracket values are respectively
    4m-4m^2/N,
    16m-16m^2/N,
    m+9-(m+3)^2/N,
    m+9-(m-3)^2/N.
The +3 candidate beats the -3 candidate; its difference from the all -2 candidate is 3(m-3)*((m+1)/N-1), nonpositive for all m>=2 (tie m=2,3). The all 4 candidate is never better. We minimized over a relaxation including all legal physical compilers; the +3 candidate meets both congruence and XOR constraints, so the physical correction in section 1 attains the bound after a large uniform shift 3L. Since every form is available, for any distinct nonzero x,y some actual form evaluates (1,1), some (1,0) and some (0,1). This proves pair contact and minimality exactly.

## 3. Replay

Independent seed enumeration of all 16384 subsets; and exact incidence-ledger constructions for m=2..10, 2035 nonzero masks. Every weight checked against the formula, variance numerator computed with BigInt to avoid cancellation. This is an incidence ledger replay, not literal subset enumeration at gigantic rank. For m=2..6 the variances are 0.8888888888888888, 1.9591836734693877, 2.5955555555555554, 3.0801248699271593, 3.4829931972789114. The proof of unique zero-mask extension is the actual gate induction in [Neményi's compiler](https://github.com/eliottcassidy2000/math/blob/31e9200d52bdbc0a1c159c7833a143ad8c94b746/research/nemenyi-davenport-conjecture16-xor-gadget-arbitrary-graph-maximal-refutation.md).

```js
const p=x=>{let n=0;for(;x;x&=x-1)n++;return n};
for(let m=2;m<=10;m++){
 const N=(1<<m)-1, base=a=>(a&(a-1))===0,D=Array(N+1).fill(0);
 const gate=(a,b)=>{D[a]++;D[b]++;D[a^b]++};
 for(let v=1;v<=N;v++)if(!base(v))gate(v&-v,v^(v&-v));
 const L=2*(N+Math.max(...D)+1);
 const target=Array.from({length:N+1},(_,a)=>a===0?0:L-(base(a)?1:0)+(a===N?1:0));
 const odd=target.map((t,i)=>(t-D[i])&1);
 for(let k=m;k>=2;k--)for(let v=1;v<=N;v++)if(p(v)===k&&odd[v]){
  let a=v&-v,b=v^a;gate(a,b);odd[a]^=1;odd[b]^=1;odd[v]^=1;
 }
 if(odd.slice(1).some(Boolean))throw Error("syndrome");
 for(let a=1;a<=N;a++){
  if(target[a]<D[a]||(target[a]-D[a])%2)throw Error("repair");
  while(D[a]<target[a])gate(a,a)
 }
 let C=Array.from({length:N+1},(_,a)=>a?3*D[a]+4*base(a):0),weights=[];
 for(let x=1;x<=N;x++){
  let W=0;for(let a=1;a<=N;a++)if(p(a&x)%2)W+=C[a];
  if(W!==3*L*(1<<(m-1))+p(x)+3*(p(x)%2))throw Error("weight");weights.push(BigInt(W))
 }
 let S=weights.reduce((a,b)=>a+b,0n),Q=weights.reduce((a,b)=>a+b*b,0n);
 if(BigInt(N)*Q-S*S!==BigInt(N+1)*BigInt(N*(m+9)-(m+3)**2)/4n)throw Error("variance");
}
```

## Fresh historical mechanisms

- [August LRC14 support-three odd defect lattice](https://github.com/eliottcassidy2000/math/blob/aa8c73c81a2c2a62f75f61ad567f572864b9a0cd/01-canon/theorems/THM-4030-lrc14-d4-affine-defect-lattice-boundary.md): its exact named relation replaces an aggregate bad-count equality by an actual lattice obstruction. Here the analog is the projective XOR syndrome, not a numerical coincidence or a proof of LRC.
- [Rule30 clock-fibre Fourier shell energy](https://github.com/eliottcassidy2000/math/blob/aa8c73c81a2c2a62f75f61ad567f572864b9a0cd/05-knowledge/results/cauchy_rule30_clock_fibre_fourier_shells_20261211.md): Parseval distinguishes aggregate squared energy from individual Fourier decay. Here the conditional Parseval formula gives the exact absolute residual rather than only relative asymptotic bias.
- [Moore57 rank-65 triple-palette budget](https://github.com/eliottcassidy2000/math/blob/aa8c73c81a2c2a62f75f61ad567f572864b9a0cd/research/moore57-rank65-palette-triple-forces-global-banks.md): a three-label trade spends the remaining slack and forces a common bank. Here the single all-basis-sum label is the cheapest nonbasis repair of the systematic odd syndrome. The Moore graph remains open.

**Boundary:** no claim about all saturated C4 sequences, optimal rank of this exact-variance compiler, or the actual global absolute shtuka. A lower relative variance from increasing tape length does not eliminate this absolute variance.
