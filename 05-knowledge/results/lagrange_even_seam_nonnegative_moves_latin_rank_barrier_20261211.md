# Pairwise seam fibers need arbitrarily large nonnegative moves

The [integer pair-switch basis](lagrange_even_seam_paired_trade_integral_basis_20261211.md) allows arbitrary signed intermediate banks. For physically nonnegative banks the situation is different. [Ramanujan's six-port example](ramanujan_even_seam_pair_trade_integral_basis_20261211.md) separates pair switches from Markov moves. In fact, at fixed read order two, **no bound independent of the number of ports** suffices for the size of a move that connects all banks in a fiber. A cyclic Latin-square bank cannot make its first nontrivial move below a logarithmic number of reports. A separate ten-port example has exact move size six, despite four being the unrestricted minimum invisible trade.

Here move size means the number of reports replaced on each side after canceling unchanged reports. Marginals include the bank size, singles and all pairs. All masks below have even parity.

## A quadratic rank barrier for Latin banks

Use three groups of p ports, indexed by the residues modulo an odd prime p, and one extra anchor port. Take the p² reports

    {anchor, row x, column y, symbol x+y},  x,y in F_p.

Any bank with the same pair marginals includes the anchor in every report. Within each of the three groups the pair counts are zero, so at most one port of that group appears in a report. Summing its singleton counts gives exactly the total bank size p², so each report uses exactly one port of each group. Row-column pair counts fix precisely one symbol for each cell; the two other cross-group pair counts say the result is a Latin square. The fiber is nontrivial: rotate the symbol names, for instance.

Suppose a move from the cyclic bank removes v triples T and inserts v triples T', after keeping the common anchor implicit. The two multiset triple lists have identical pair and singleton counts. Form an integer matrix A with one row per removed triple (i,j,k), recording the linear equation R_i+C_j-S_k=0 in variables for the three port groups. Form B from the inserted triples in the same way. For every real vector of variables w the marginal equality gives the *quadratic* identity

    ||A w||² = ||B w||².

Indeed the square of one equation uses only singles and pairs. Thus B kills ker A over the reals, and B lies in the rational row span of A since both matrices have integer entries. Let r be the rational rank of A and choose a nonzero r by r minor. By Hadamard's determinant inequality its absolute value is at most 3^(r/2), because each restricted row has Euclidean norm at most sqrt(3). If p>3^(v/2), that minor stays nonzero modulo p, while every (r+1)-minor of the stacked matrix [A;B] stays zero. It follows that B lies in the row span of A over F_p too.

Now substitute the original port labels themselves as the variable vector over F_p. They solve A by construction, hence solve B. But there is only one legal cyclic-addition symbol at every row-column cell. The row-column marginals then force T'=T. Contradiction for a nontrivial move. Therefore

    v >= 2 log_3 p

is necessary for even the first nonnegative step out of this bank. In terms of m=3p+1 seam ports the required size is unbounded. This only uses one fiber for each m; no claim that the logarithmic bound is optimal is made. For example swapping two original row labels gives a move of size 2p.

## Ten ports: an exact six-report threshold

Use nine point ports and one fixed anchor. Start with the 12 reports formed by adjoining the anchor to each line in the affine plane F_3², with triples the three points of a line. Every bank in this fiber consists of anchored triples. The anchor is fixed by its singleton count; writing W for the number of other selected ports in a uniformly sampled report, its singleton and pair counts give E W=3 and E W(W-1)=6, hence Var W=0. Each point pair occurs once. Thus the entire fiber is exactly the Steiner triple systems on nine labeled points, interpreted as exact covers of the 36 point pairs.

One can already see why the four-report equality moves fail at the affine-line bank. The [minimum-trade classification](lagrange_even_seam_minimum_trade_classification_20261211.md) says they use three disjoint toggle blocks. On either parity side of the toggle cube all four reports have constant weight. There the three toggle signs are distinct characters, so each block must swap equal quantities in and out. Each uses at least one of the three point positions, hence they are pairs and there are no other fixed point positions. The four triples would then form the usual four-triple configuration on six points, each point in two triples, with any two triples sharing one point. Label the six points by edges of K4, with triples the stars of K4. In F_3² each star sums to zero. Subtract the sums for two opposite pairs of stars: twice the difference of the corresponding opposite edges is zero, so those two points would coincide. This contradicts six distinct point ports.

The exact finite check below finds 840 labeled completions. None differs from another by fewer than six reports. The graph using moves of size six is connected and 36-regular. Thus the exact Markov move threshold *within this fiber* is six. No classification of other ten-port fibers is claimed.

```js
const P=[];
for(let i=0;i<9;i++) for(let j=i+1;j<9;j++) P.push([i,j]);
const id=(i,j)=>P.findIndex(([a,b])=>a===i&&b===j);
const T=[], inc=Array.from({length:36},()=>[]);
for(let x=0;x<9;x++) for(let y=x+1;y<9;y++) for(let z=y+1;z<9;z++){
  const pairs=[id(x,y),id(x,z),id(y,z)], i=T.length;
  T.push(pairs.reduce((s,j)=>s|(1n<<BigInt(j)),0n));
  for(const j of pairs) inc[j].push(i);
}
const full=(1n<<36n)-1n, banks=[];
let visits=0;
function dfs(used,word){
  visits++;
  if(used===full){banks.push(word);return;}
  const missing=full^used, bit=missing&-missing;
  for(const i of inc[bit.toString(2).length-1])
    if(!(used&T[i])) dfs(used|T[i],word|(1n<<BigInt(i)));
}
dfs(0n,0n);
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const parent=banks.map((_,i)=>i), deg=banks.map(()=>0), hist={};
function root(i){for(;i!==parent[i];i=parent[i]);return i;}
for(let i=0;i<banks.length;i++) for(let j=i+1;j<banks.length;j++){
  const d=12-pop(banks[i]&banks[j]);
  hist[d]=(hist[d]||0)+1;
  if(d===6){++deg[i];++deg[j];parent[root(i)]=root(j);}
}
if (visits!==8863 || new Set(banks).size!==840 || banks.length!==840 ||
    Math.min(...Object.keys(hist).map(Number))!==6 || deg.some(x=>x!==36) ||
    new Set(parent.map((_,i)=>root(i))).size!==1) throw Error("audit");
console.log(hist); // 6:15120, 8:11340, 9:63840, 10:90720, 11:90720, 12:80640
```

Realize these even masks by unions of matching factors on rooted class-1 K_(m,m). All named factors occur positively in each bank: the anchor occurs always and each other factor has positive singleton count. Thus these are obstructions with positive edge coverage and no common padding, not artifacts of banks that cannot be physically read.
