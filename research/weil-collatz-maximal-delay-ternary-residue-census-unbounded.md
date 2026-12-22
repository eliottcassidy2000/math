# Maximal-delay Collatz: modular census without huge seeds, exact first resonance distribution, and unbounded counts

**PROVED given [Riemann's forced length-chain theorem](https://github.com/eliottcassidy2000/math/blob/67cf8c3391edbdfa11fc6957d9f7625c821123b6/research/riemann-collatz-maximal-delay-forced-chain-and-18-state-resonance.md).** This concerns positive eventual-alternating normalized MSB-first DFAO tapes at maximal entry time N=2^(m-2), m>=6. No arbitrary automatic or nonperiodic exclusion is claimed. The new count algorithm never constructs the height 2^N, the count is O(m), and the maximal-delay census is **unbounded** as m varies. The first four-odd resonance gives counts 4,5,6,7,8 at different state budgets, not a constant gain of two on every multiple of 18. The first possible 16-odd highest block is at m=2,180,542.

## 1. Keep only the future exact divisibility budget
Use shifted height z=y+1. If a reverse block has length B, the two legal maps are
    even: z -> 2^B z -(2^B-1),
    odd:  z -> 2^B z /3^B   provided 3^B|z.
The blocks have lengths 2^(l-1), l decreasing from m-3 to 1, then address zero of length1. In a branch with remaining total block length R, store only z mod 3^R. Both legality of the current odd move and the exact resulting residue mod 3^(R-B) are determined. For the even move simply discard B precision digits from the output; for the odd move division by 3^B is exact on a canonical residue and the error is a multiple of 3^(R-B). Inductively these are sufficient data for **every** remaining decision, not an approximate simulation. Every branch word decodes to a distinct actual seed by the uniqueness of physical parity prefixes.

## 2. Highest block tests and an O(m) count
For highest selected odd block l>=1, let B=2^(l-1). Its entering y=2^(N+1-2^l) and N=2^(m-2). The exponent d=N+1-2^l is odd and positive. LTE gives v3(y+1)=1+v3(d). Hence the full gate is
    2^(m-2) ≡ 2^l-1 (mod 3^(B-1)).
For l>=2 it first requires l odd (even l impossible modulo 3). Moreover B<=1+log_3(d)<1+(m-2)log_3 2 < m. Let Bmax be the largest power of two <=1+floor((m-2)log_3 2). All higher blocks are forced even. There are at most log2(Bmax)+1 selectable block bits plus address0, hence <=4 Bmax <=4m possible leaves. In particular maximal-delay count is O(m), though actual heights have exponentially many bits in m.

For exact algorithm, test each permissible odd l from small modulus upward, stopping at the first failed residue. The largest passing l=L defines the remaining total R=2^L. Initialize
    z=(2^(N+1-R)+1) mod 3^R
by reducing N+1-R modulo phi(3^R), computing N modulo that phi without constructing N. The residue recursion above gives all branches. R=O(m), and exponentiation and each arithmetic operation use O(m)-bit quantities or less, so this is polynomial in the state budget, not in the length of the physical tape. The gate calculation can also use huge m represented in binary, stopping at early failed precision; no efficiency claim polynomial in log(m) in every worst case.

## 3. Exact four-odd resonance distribution and correction
For l=3, the gate is m≡0 mod18. Put m=18j, and post-block shifted height
    z = 16(2^(N-7)+1)/81.
To count all additional branches with this highest block, only z mod81 matters. For two remaining length-one moves define
    C(z)=1+1[z≡2 mod3]+1[z≡0 mod3](1+1[z≡0 mod9]).
The l=2 even move contributes C(4z-3); its odd move contributes C(4z/9) only if 9|z. Thus the exact number of l=3 additions is
    A(z)=C(4z-3)+1[9|z] C(4z/9).
It ranges 1..5. There are three baseline seeds for these even m, so the total when no higher gate passes is 4..8.

In particular m=36 gives z=34 mod81, hence A=1: only four seeds. The statement that every multiple of 18 has both extra branches from the first m=18 case needs this correction. At m=36, after choosing l3 odd and l2 even, the actual shifted height is 1 mod3, so the address-one odd inverse is not legal. Other first examples:
    m=18: z=60, total5
    m=36: z=34, total4
    m=72: z=63, total6
    m=234: z=72, total7
    m=396: z=0, total8.

The distribution is exact: as j runs mod81, z runs bijectively mod81. For distinct j,j', LTE gives v3(N_j-N_j')=3+v3(j-j'), because ord_27(2)=18 and v3(2^18-1)=3. Since the exponent difference is even, LTE again gives v3(2^(N_j-7)-2^(N_j'-7))=4+v3(j-j'); the division by81 subtracts 4, and 16 is a unit. Thus z preserves the 3-adic distance of the block index. Counting z mod81 gives additions 1:27, 2:36, 3:12, 4:5, 5:1. The resulting lower-block count distribution over each period1458 in m is
    total 2:729, 3:648, 4:27, 5:36, 6:12, 7:5, 8:1.
This full distribution applies wherever higher gates are absent, and all these seeds remain available when they open.

## 4. Next highest block and unboundedness
2 generates the units mod 3^k (v3(2²-1)=1 and LTE). For each odd l>=3 the opening gate is one exact discrete-log residue class modulo 2*3^(B-2). Lift the discrete-log exponent one digit by testing e+j*period, j=0,1,2.

For l=5, B=16, the first positive state budget is 2,180,542, with period 9,565,938. To verify no higher l opens earlier, B<m restricts odd l to 7,9,...,21. At just precision 3^18 their first state-budget residues respectively are
    13707752, 49493154, 107232190, 16693100,
    62301390, 222062374, 108143786, 115920720.
All exceed 2,180,542; their common period is 258,280,326, and precision18 is necessary for each of those larger gates. Hence the lower-block period above is exact throughout 6<=m<2,180,542. The residue compiler gives five seeds at the first l5 gate (paths 000000,000010,000011,100000,100001 from block5 down to zero).

For unboundedness, take any odd l>=3 and impose the stronger residue
    2^(m-2) ≡ 2^l-1 (mod 3^(2^l-1)).
Its solution class is nonempty by the primitive root property, and all sufficiently large positive m in the class admit the block. Now the entering shifted height has v3>=2^l, enough to pay all odd blocks l,l-1,...,1 and address0 consecutively. At any one of these l+1 choices, one can stop the odd run and take every later block even, obtaining l+1 distinct new seeds with highest odd block l. In addition m is even (by residue mod3), so the three baseline paths are legal. Therefore there are **at least l+4** maximal-delay seeds on the specified infinite state-budget progression. Counts are unbounded, not merely an infinite departure from 2/3. For l5 the first strong gate is m=137,425,979,791,444, exact count14 by the modular compiler; l7 first strong gate m=358986558976297748179095594836139316509010112133141660441782 has exact count21. These giant budgets never require materializing the corresponding seeds or length-N tapes.

## 5. Three archive routes
- [5-adic exponent menu](https://github.com/eliottcassidy2000/math/blob/c8c8685f0e41efaa28c5cfb9c99fc2af4aa97629/research/riemann-collatz-five-adic-exponent-menu-15-20.md): digit lifting of named exponent phases, rather than an unrestricted residue heuristic, is the discrete-log gate here.
- [Singer unscaled repunit prefix](https://github.com/eliottcassidy2000/math/blob/c8c8685f0e41efaa28c5cfb9c99fc2af4aa97629/05-knowledge/results/erdos44_singer_unscaled_repunit_prefixes_20261211.md): keeps the prime-coordinate cyclic order and denominator separately; the exact ternary valuation fixes the allowable state-budget progression.
- [Absolute shtuka inverse denominator budget](https://github.com/eliottcassidy2000/math/blob/c8c8685f0e41efaa28c5cfb9c99fc2af4aa97629/research/absolute-shtuka-marked-return-inverse-denominator-sharp-gap-budget.md): remaining divisibility precision is spent explicitly at each inverse step; here the exact scalar clipped budget depends on the remaining physical block length.
Principia is read-only; this is a restricted alternating-tail census, not a solution to QPOLY.

## 6. Standalone exact replay
```js
function pow(a,e,m){let z=1n;for(a%=m;e;e>>=1n,a=a*a%m)if(e&1n)z=z*a%m;return z}
function count(m){m=BigInt(m);let L=1,gates=[1];for(let l=3,B=4n;B<=m-1n&&BigInt(l)<=m-3n;l+=2,B*=4n){let mod=3n,target=(1n<<BigInt(l))-1n,ok=true;for(let k=1n;k<B;k++,mod*=3n)if(pow(2n,m-2n,mod)!==target%mod){ok=false;break}if(ok){L=l;gates.push(l)}}let total=1n<<BigInt(L),M=3n**total,phi=2n*M/3n;let e=(pow(2n,m-2n,phi)+1n-total)%phi;e=(e+phi)%phi;let z=(pow(2n,e,M)+1n)%M,paths=[];function rec(l,z,M,word){let B=l===0?1n:1n<<BigInt(l-1),d=3n**B,Q=M/d,k=pow(2n,B,M);let v=(k*z-k+1n)%Q;if(v<0n)v+=Q;if(l===0){paths.push(word+"0");if(z%d===0n)paths.push(word+"1");return}rec(l-1,v,Q,word+"0");if(z%d===0n)rec(l-1,((z/d)*k)%Q,Q,word+"1")}rec(L,z,M,"");return {L,gates,paths,count:paths.length}}
function dl(x,k){let e=x%3n===1n?0n:1n,P=2n,M=3n;for(let j=2;j<=k;j++){M*=3n;let found=false;for(let u=0n;u<3n;u++){let t=e+u*P;if(pow(2n,t,M)===x%M){e=t;found=true;break}}if(!found)throw Error("no log");P*=3n}return{e,P}}
let hist={};for(let m=6;m<6+1458;m++){let k=count(m).count;hist[k]=(hist[k]??0)+1}
console.log("one period",hist);
let rows=[];for(let l=3;l<=21;l+=2){let B=2**(l-1),k=Math.min(B-1,18),v=dl((1n<<BigInt(l))-1n,k);rows.push([l,k,String(v.e+2n),String(v.P)])}console.log("first gates",rows);
for(let m of [18n,36n,72n,234n,396n,2180542n,137425979791444n,737264716387235361181181621786n,358986558976297748179095594836139316509010112133141660441782n])console.log(String(m),count(m));
```
