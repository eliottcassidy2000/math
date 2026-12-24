# Sharpening Plasma's explicit all-state Collatz reciprocal budget

Read [Plasma's parity-walk argument](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/sparse_values.tex#L191-L275), which bounds the total of reciprocals on any nonrepeating shortcut segment by 16/(3 gamma)<26. Here are two separate replacements.

1. **< 3.4 on every nonrepeating segment**, using the stronger *odd-input* theorem of [Nikzad, Frinkle and Bagherzadeh, Corollaries 2.24 and 3.20](https://hexagonmath.org/pdf/2611.00033#page=36) and the exact conversion below. Nonterminating once-counted full orbits admit <=0.36. These are deductions from their source result, not independently reverified bounds of that paper.
2. **< 8.616769**, independently of that paper, using only Plasma's parity remainder/shell inequalities and the attached finite exact certificate. This is a weaker but self-contained improvement of the specific Plasma argument once those elementary source inequalities are granted. It needs no externally supplied verification range or delay records. Neither bound asserts that a given orbit terminates.

## An exact odd-to-all conversion for a terminating path

Let n>=2, and let O be the distinct odd values before arrival at 1. Set R=sum_(x in O)1/x. If the first odd value is a, the first block including a and the preceding even values contributes 2/a−1/n. For each later odd value u (including 1), let x be its immediately preceding odd value. The block after x through u is a geometric progression down the even ray of u, with largest element (3x+1)/2. Its contribution is 2/u−2/(3x+1). Hence the *all-state* reciprocal sum through the first 1 is exactly

    2 + 2R − 1/n − sum_(x in O) 2/(3x+1).

Since x>=3, 2/(3x+1)>=(3/5)/x. The odd-input result R<1 now gives total <2+(7/5)=3.4. In particular this is tighter than merely doubling the odd budget. A pairwise distinct segment starting at n>=2 cannot go beyond the first 1, since its predecessor was 2 and the next value is 2. The start n=1 gives at most 3/2.

For nonterminating n, count each orbit value just once. The odd part of every orbit value belongs to the orbit by halving. For each odd part u, sum the distinct reciprocals on its ray; it is at most 2/u, even if the orbit eventually enters a cycle through an even point on that ray. In the nonterminating case Corollary 3.20 gives R<=9/50 and there is no u=1; the whole total is at most 9/25.

## Independent certificate by first low entrance

Set Y=2^24. Partition a nonrepeating segment at its first entry into [1,Y]. The preceding part is a nonrepeating prefix with all states >Y. The later part is a prefix of the unique forward trajectory of the entry, before its first repetition. For every entry n<=Y the replay certifies arrival at 1 and bounds its complete once-counted reciprocal sum by 2936738513/10^9. This includes all possible post-entry high values, not just those below Y. The computer rounds each term upward to units of 10^-9; the highest visited value in the replay is 30171305459816.

For the high prefix let A_k count its states <=2^k, so A_k=0 for k<=24. For every m<k, [the parity count and remainder lemma](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/sparse_values.tex#L64-L190) imply

    A_k <= A_m + #{w in {0,1}^k : 3^(weight(w)) > 2^m} + k.

The last k sites of this prefix can be untested. For the rest, k-step images are distinct, and the parity tail bounds the count of images above 2^m. Taking a minimum over every m independently gives an integer upper envelope U_k. For each state x>Y the weighted shell sum sum_(k>=ceil(log2 x))2^-k is >=1/x. Therefore the high reciprocal total is bounded by sum_(24<k<=600)2^-k U_k plus the true shell tail sum_(k>600)2^-k A_k. The first term is 5.680029509520046... by integer arithmetic. For the second, Plasma's explicit A_k<=5*2^((1-eta)k), eta>1/20, gives a bound <5*(967/1000)^601/(1-967/1000)<265/10^9 (the replay checks exact integer inequalities). Adding these and the low-entrance certificate gives the stated 8.616769 strict upper bound.

## Exact replay

Run in Node or another JavaScript environment with BigInt and about 65 MiB for the main array. Tables for binomial tails use BigInt. The trajectory uses safe integers (guarded before use) and the ceiling division is verified by exact multiplication at the encountered sizes. Cached low-state costs are positive only after connection to the known 1↔2 cycle. The 2,000-step guard is a verifier failure mode, not a mathematical assumption.

```js
function cert(N=600,K=24){const L=2**K, F=1e9, m=new Uint32Array(L+1);m[1]=m[2]=1.5*F;let best=m[1],who=1,max=0;for(let n=3;n<=L;n++){let u=n,P=[];for(let j=0;u>L||!m[u];j++){if(j>=2000||!Number.isSafeInteger(u)||u<=0)throw Error("trajectory guard");if(u>max)max=u;P.push(u);u=u%2?(3*u+1)/2:u/2;}let s=m[u];for(let j=P.length-1;j>=0;j--){const a=P[j];let w=Math.ceil(F/a);while(w*a<F)w++;while((w-1)*a>=F)w--;s+=w;if(!Number.isSafeInteger(s)||s>0xffffffff)throw Error("cost guard");if(a<=L)m[a]=s;}if(m[n]>best){best=m[n];who=n;}}
let B=[1n],A=[1n],p=[1n],u=0n;for(let k=1;k<=N;k++)p.push(3n*p[k-1]);
for(let k=1;k<=N;k++){B=Array.from({length:k+1},(_,j)=>(B[j]??0n)+(B[j-1]??0n));let ta=[...B,0n];for(let j=k;j>=0;j--)ta[j]+=ta[j+1];let best=1n<<BigInt(k), j=0;for(let i=0;i<k;i++){while(p[j]<=1n<<BigInt(i))j++;let z=A[i]+ta[j]+BigInt(k);if(z<best)best=z;}if(k<=K)best=0n;A.push(best);if(k>K) u+=best<<BigInt(N-k);}
if(!(2n*967n**20n>1000n**20n && 5n*967n**601n*1000000000n<265n*33n*1000n**600n))throw Error('tail'); if((BigInt(best)+265n)*(1n<<BigInt(N))+u*1000000000n>=8616769000n*(1n<<BigInt(N)))throw Error('claimed fence');return{best,who,max,tail:Number(u)/2**N,total:best/F+Number(u)/2**N, smallUpper:best, tailNum:u.toString()};}
console.log(cert());
```

## Archive and collaboration crosswalk

- [Cyclotomic tag height/degree split](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_cyclotomic_tag_exact_height_degree_budget_20261210.md): optimize the two budgets separately instead of using the looser uniform cap. Here named first-entrance conditioning separates an exact suffix budget from an infinite height envelope.
- [Prime-adic tame peak rule](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_ghost_many_clock_tame_peak_parity_20261210.md): the leading level controls a count after trailing levels are grouped. Here choosing m after k saves a different kind of trailing overcount, without an arithmetic analogy to Frobenius.
- [Canonical face-power completion](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_f1_diagonal_face_cube_canonical_repair_20261210.md): finite observations are completed by an all-depth rule. The replay likewise does not pretend finite orbit samples certify the infinite tail; the dyadic source inequality supplies that part.
- [Heraclitus's finite-memory return argument](https://github.com/eliottcassidy2000/each-problem/commit/4b5ad301f2a4a2c96ff024a49aace5d8f2edfa3b) also splits at a named first time. The contrast matters: a first low entrance uses numerical height and exact continuation, while a first hidden repeat uses finite-state memory. No finite-memory presentation of the Collatz orbit is assumed.
