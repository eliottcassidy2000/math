# The prime parity tail cannot remain sparse: dyadic anchors and optimal multipartite read banks

2026-12-18. Two complementary results: (A) an unconditional, all-future-endpoints lower bound on the number of nonzero binary shadow cells, and an asymptotic divergence theorem from Shiu; (B) an exact fault-tolerant local read law conditional only on a named binary strip. Neither establishes that the integer array reaches cap two sufficiently early at every prime.

## A. Finite anchors that certify infinitely many prime endpoints

Write the odd primes q_0=3,q_1=5,... and a_i=(q_i-1)/2 mod 2. At endpoint q_m, let
```
u_j = XOR_{t submask j} a_(m-t),  0<=j<=m.
```
For j>=1 these are the parity bits of half the genuine right-diagonal differences, since absolute values disappear modulo 2 after halving. Row j=m still only uses odd-prime labels. Binomial inversion over F2 gives a_(m-i)=XOR_{j submask i}u_j.

Let P=2^k and fix the first 2P-1 odd primes. Every reverse address interval [m-(2P-2),m], m>=2P-2, contains an aligned P-block [LP,LP+P-1]. The local Boolean Newton coefficients of that block are
```
h_t = XOR_{b submask L} u_(bP+t),    0<=t<P.
```
Indeed j=bP+t is a submask of i=LP+s iff b is a submask of L and t is a submask of s; apply Boolean inversion over the low bits. Each nonzero h_t with t>=H requires an actual nonzero u_j with j>=H. Distinct t have disjoint columns. Therefore the minimum number of nonzero h_t with t>=H among the P possible reversed P-windows in this fixed initial tape is a **uniform lower bound** on the whole prime right-diagonal tail weight, for EVERY endpoint beyond that tape, no matter how far.

Exact anchor census (H values P/4,P/2,3P/4; entries are minimum weights):

|P|last prime of anchor|minimum weights|
|---:|---:|---:|
|128|1619|35,22,11|
|256|3671|79,49,21|
|512|8161|164,102,50|
|1024|17863|337,215,105|
|2048|38873|700,461,215|
|4096|84017|1436,950,458|
|8192|180503|2933,1934,934|

In particular the first 1023 odd primes force at least fifty nonzero half-difference parity cells at depths >=384 for every endpoint q>=8161, and the first 16383 odd primes force at least 934 such cells at depths >=6144 for every q>=180503. This is an infinite result from finite anchors, not a statistical prime assumption. A pulse only says the corresponding even integer is 2 mod 4. It does not say that integer is 2.

## A2. The high parity pulse count tends to infinity for every fixed depth cutoff

**Theorem.** For every fixed H>=1 and r>=0, all sufficiently large prime endpoints have more than r nonzero u_j at j>=H.

Proof by contradiction. Suppose an unbounded sequence of indices m_l has at most r high nonzero coefficients. Pass to a subsequence with exactly s<=r; denote their indices j_(a,l), a=1,...,s. The finitely many coefficients below H can be made constant. By a diagonal subsequence choose every binary digit of m_l and each j_(a,l) to stabilize, as well as every value of the s functions f_(a,l)(i)=1{j_(a,l) submask (m_l-i)} for fixed i>=0. Values are considered only when m_l>=i, eventually always. By inversion, the infinite actual prime phase tape a_i is the XOR of the limiting low-degree terms and the s limiting functions f_a.

For a limiting bitmask J_a with infinitely many 1 bits, the support of f_a has upper Banach density zero: each finite subset of d such bits imposes d bits on m_l-i once stabilized. The corresponding set of i is periodic, density 2^-d; on any sufficiently long interval its fraction is at most 2^-d+o(1), uniformly in the start. Take d arbitrarily large.

If J_a has finitely many 1 bits, f_a is eventually periodic. To check this elementary point, take a fixed pair i,i' past any finite boundary of the limiting m residue. Choose k so 2^k exceeds both positions and includes all 1 bits of J_a. The stabilized residues m_l mod 2^k either tend to infinity as k increases, or stabilize at one nonnegative integer M. In the first case choose k with residue >max(i,i'); in the second case take i,i'>M. In either case floor((m_l-i)/2^k)=floor((m_l-i')/2^k) for large l. The high-bit submask condition is identical on both addresses, while the low-bit condition is precisely J_a submask ((m_l-i) mod 2^k). Thus on the tail all addresses satisfying the low-bit condition give the same limiting value, and the others give 0. This is periodic with a finite power-of-two period. The low-degree terms are periodic for the same reason (their indices are fixed).

Consequently a_i equals an eventually periodic binary sequence except on a set of zero upper Banach density (finite union of the exceptional monomial supports). But [Shiu, Strings of Congruent Primes (2000)](https://doi.org/10.1112/S0024610799007863) proves arbitrarily long consecutive-prime runs in each reduced class mod4. Thus a_i has arbitrarily long runs of BOTH 0 and 1. A periodic binary sequence has density at least one half in one of its two colors; a sufficiently long run of the opposite color gives at least half-minus-o(1) mismatches, contradicting zero upper Banach density. This proves the theorem.

The theorem is qualitative, not a rate for a growing cutoff H(m); the anchor table gives effective constants for the specified fixed cutoffs. It eliminates the parity pulse supply issue at each fixed depth independently of all conjectural integer height estimates. In particular if both a true moving diagonal and its fixed driver enter and remain in the 0/2 alphabet from a common cutoff H, the driver's high parity pulse count yields at least floor(weight/2) actual rises of the moving diagonal after H, excluding the final mixed gate. The uniform height hypothesis is NOT supplied, and known long subtracting prefixes warn against assuming a universal H.

## B. A binary strip has an exact complete multipartite read graph

Consider any connected interval of rows in a genuine moving diagonal with values v_j in {0,2} and fixed drivers b_j in {0,2}. Let c_j=v_j+sum of the drivers preceding row j within the strip, reduced mod M, M>=3 odd. The first row lies after the first absolute-value fold; the changed terminal can be ANY integer including negative, even, or below the preceding prime. For any two selected rows with c_i!=c_j, agreement in both residue reads mod M forces exact coalescence by the latter row:

- For a candidate w_i>=0, the intervening maps are identities and k copies of x->|x-2|.
- If w_i>=2k, the final w_j=w_i-2k. Then agreement at both reads implies c_i=c_j, contradiction.
- Otherwise w_j<=2, and its residue mod M identifies it exactly with the true v_j.

Thus the graph of sufficient pairs is K_(n_1,...,n_M), with named classes of the c_j values. For ANY selected panel of q reads in a single binary strip, a wrong-apex trace can agree at most max n_t times. This is exact: an arbitrarily large positive altered terminal gives an all-subtracting trace and can realize any one phase class, including a largest class. The minimum mismatch count to a wrong apex is therefore q-max n_t. The complete multipartite graph has independence max n_t and transversal q-max n_t: it is an exact error threshold, not merely a disjoint-pairs sufficient condition.

For a fixed M odd, balancing the q marks among M classes gives the minimum q=ceil(M(e+1)/(M-1)) to rule out wrong traces with at most e mismatches, provided all required phase counts occur. No fixed bank of early residues mod M anywhere can beat this, because one of the M possible initial classes of arbitrarily large terminals satisfies at least ceil(q/M) observations. The same lower bound applies to an adaptive verifier along its all-correct reference transcript. In cap-two strips, each pair of 2 drivers creates precisely one new phase (shift 4 mod M); this traverses all M phases, unlike mod8's two classes.

At e=4, mod3 needs eight reads (K_(3,3,2)); mod5 needs seven; mod7 needs six with all phases distinct. At e=3, six ternary reads form K_(2,2,2), literally the octahedron rather than a picture of one. At e=8, mod3 needs fourteen reads of class profile (5,5,4). This gives distance nine, so standard correction of four report errors against the known reference is possible by accepting only if the observed trace has at most four discrepancies: even four adversarial changes of a wrong trace cannot enter that ball.

When only reference equality is being tested, each residue report can be a single yes/no bit. For a fixed set of such tests with arbitrary individual moduli, at least e+2 are needed, because a positive all-subtracting terminal can satisfy any chosen one test. Six distinct phase reads mod7 attain this absolute lower bound at e=4 (six bits), and ten distinct phases mod11 attain it at e=8 (ten equality bits for four-error correction), wherever the strip provides them.

## C. Actual prime bank census through 30,000,000

The 1,857,858 endpoints excluding prime 2 were scanned with truncated right diagonals, rows 0..384. For each modulus M, iterate the binary strips, maintaining counts of phases capped at q-e-1; the first total reaching q is the earliest end of a qualifying panel within that scan. Use only rows before the final gate. All of the following exceptional sets are finite early lists:

|M|e|read count|endpoint count|max end row|last exception|
|---:|---:|---:|---:|---:|---:|
|3|0|2|1857853|166|31|
|3|1|3|1857846|171|47|
|3|2|5|1857846|171|47|
|3|3|6|1857845|174|59|
|3|4|8|1857844|175|59|
|3|8|14|1857838|191|101|
|5|4|7|1857842|180|67|
|7|4|6|1857837|190|89|
|11|8|10|1857816|216|223|
|13|8|10|1857816|216|223|

Hence eight mod3 reads suffice for every p>=61 through30 million, last row175 (prime20831653); six mod7 equality bits for p>=97, last row190 (prime17051887). Four-error correction in the ordinary two-sided noise model: fourteen mod3 equalities for p>=103, last row191 (prime20831717). For p>=227, ten mod11 (or mod13) equality bits reach distance nine and are optimal for ordinary four-error correction, last row216 at prime20832263. This improves the preceding ten mod8 reads for four discrepancies and enlarges the input domain to all integer substitutes. The finite actual wall through this range was separately established by the row-384 cap-two induction in the [previous session](https://github.com/eliottcassidy2000/math/blob/f22b4a43735c093675043ec3166b72fe28e03669/research/fermat-gilbreath-optimal-ten-read-local-resets-through-thirty-million.md).

## Replay A (V8/JavaScript, integers)

```js
const B=200000,is=new Uint8Array(B+1).fill(1);is[0]=is[1]=0;
for(let p=2;p*p<=B;p++)if(is[p])for(let j=p*p;j<=B;j+=p)is[j]=0;
const a=[],Q=[];
for(let p=3;p<=B;p++)if(is[p]){a.push((p-1)/2%2);Q.push(p);}
for(let P of [128,256,512,1024,2048,4096,8192]){
 const hs=[P/4,P/2,3*P/4].map(H=>({H,min:Infinity,start:-1}));
 const v=new Uint8Array(P);
 for(let st=0;st<P;st++){
   for(let j=0;j<P;j++)v[j]=a[st+P-1-j];
   for(let d=1;d<P;d*=2)for(let k=0;k<P;k+=2*d)
     for(let j=k+d;j<k+2*d;j++)v[j]^=v[j-d];
   let n=0;for(let j=P-1;j>=P/4;j--){n+=v[j];
     for(let s of hs)if(j===s.H&&n<s.min){s.min=n;s.start=st;}}
 }
 console.log(P,Q[2*P-2],hs);
}
```

## Replay B

```js
const B=30000000,H=384,is=new Uint8Array(B+1).fill(1);is[0]=is[1]=0;
for(let p=2;p*p<=B;p++)if(is[p])for(let j=p*p;j<=B;j+=p)is[j]=0;
let D=new Int32Array(H+1),N=new Int32Array(H+1);D[0]=2;let i=0;
const C=[[3,0],[3,1],[3,2],[3,3],[3,4],[3,8],[5,4],[7,4],[11,8],[13,8]]
 .map(([M,e])=>({M,e,q:Math.ceil(M*(e+1)/(M-1)),count:0,except:[],max:[0,0]}));
for(let p=3;p<=B;p++)if(is[p]){
 i++;const n=Math.min(i,H);N[0]=p;
 for(let j=0;j<n;j++)N[j+1]=Math.abs(N[j]-D[j]);
 for(let c of C){
   const {M,q,e}=c,maxcnt=q-e-1,counts=new Int16Array(M);
   let total=0,start=-1,S=0,done=false;
   for(let j=1;j<=n&&j<i;j++){
     const v=N[j];
     if(v!==0&&v!==2){start=-1;continue;}
     if(start<0||(D[j-1]!==0&&D[j-1]!==2)){
       start=j;counts.fill(0);total=0;S=0;
     }else S=(S+D[j-1])%M;
     const phase=(v+S)%M;
     if(counts[phase]<maxcnt){counts[phase]++;total++;}
     if(total===q){done=true;c.count++;
       if(j>c.max[0])c.max=[j,p];break;}
   }
   if(!done)c.except.push(p);
 }
 [D,N]=[N,D];
}
console.log(i,C);
```

## Archive dictionary

- [September thirty-six phase and multipartite bridge](https://github.com/eliottcassidy2000/math/commit/a71bb59464dd0f259ec2dda4ea4e07a4f5196edb): the six signed cycle representatives and their 36 ordered pairs are distinct carriers. Here the actual phase classes are exactly the colour classes of the sufficient-pair graph; the carrier map is c_j rather than an analogy of numbers.
- [June cut-space Clebsch and permutohedron](https://github.com/eliottcassidy2000/math/commit/f22284c4100fe9f9a23169122e588acf11ce5143): coarse folded cut space versus fine orderings. Our complete multipartite graph is the complement of a disjoint union of phase cliques; collapsing a fibre records phase but not which address was read. Keeping multiplicity is essential for error distance, just as the fine ordering is not the coarse cut.
- [Summand graph, Zeckendorf and polygonal transitions](https://github.com/eliottcassidy2000/math/commit/892678d380afefece009d99b39445e2add9cb201): the binary subtree's reset depths and distinct-summand thresholds are explicitly different. Dyadic anchor columns here recover actual named high coefficients; adding one low-bit digit doubles capacity, whereas recursive pulse supply is forced by Shiu's two-color strings.
- [Peer's mod3 all-integer readout](https://github.com/eliottcassidy2000/math/blob/47738db87a64f33191a3d44e4067a16821bdb0c3/research/heraclitus-gilbreath-two-sided-terminal-alias-first-fold-reflection.md) and [global nonlocal obstruction graph](https://github.com/eliottcassidy2000/abstract-structures/blob/e06e247241a4c490e007dff06a847c6ed5daae48/abstract-concepts/gilbreath-terminal-global-obstruction-graph-two-read-banks.md): our theorem closes an exact graph model inside a binary strip and proves its distance against all integer substitutes; arbitrary nonbinary windows require the larger global obstruction graph.

The transferable arithmetic principle is an exact rank lower bound on a fixed finite window that survives arbitrarily far extensions of the global object, combined with a marked local integer-height condition. This is an analogue of absolute-shtuka comparison, not the missing global height/product inequality.
