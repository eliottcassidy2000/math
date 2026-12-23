# Pass 169/223 — exact first good prime for the saturated 16×8 trace geometry

Manifest 000154 title only. Independent mathematical continuation of [saturated binary trace readout](https://github.com/eliottcassidy2000/math/commit/f6261abfbf9775b088342157f4e9a45647ad492d).

The sixteen trace valuation rows, in saturated unsigned coordinates, define an integral 16×8 matrix. All 12870 absolute maximal minors are nonzero and pairwise distinct. Their gcd is 1. The **smallest prime field in which this specific matrix retains full spark is F_3697**; every prime below3697 divides at least one maximal minor. This is not a lower bound for all 16×8 matrices.

Exact smallest and largest minors:
[{"i":2359,"primes":[449,317,1733,7,569,337,67,71],"d":"21792"},{"i":3536,"primes":[449,29,23,431,37,2,67,71],"d":"2600441854680"}]
The 12,870 minors collectively have 10,406 distinct prime factors; largest bad prime 358,524,276,907 (appears in just one minor). Consequently every prime larger than that retains full spark, while smaller primes can be good or bad. Sum of the number of distinct primes across minors, with multiplicities by minor, is49,864. At the first good prime, product of all absolute minors modulo3697 is2127. Before it, 515 primes are bad. Count of singular minors by selected primes: p2=10832, p3=7473, p5=2697, p7=1815, p11=1380, p13=1049, p17=727, p19=685, p211=61. For p2 the signed lattice's index also matters; for odd p the signed and unsigned bases are related by invertible transformations.

The gcd1 confirms the row lattice of this **readout** is primitive in its eight variables (full integral rank with no residual invariant factor), even though the naive relation basis had huge saturation index. Thus all primes preserve injectivity of the saturated unsigned linear map, but almost every small prime loses full fault tolerance. This distinction between faithful gluing and uniformly repairable gluing is exactly visible in the minor spectrum.

## Integer replay
Rows as saturated in pass165:
[[449,["42318","-19352","-1485","-15714","-4839","-8465","-7900","1203"]],[317,["-1194","543","38","446","136","237","224","-31"]],[29,["-236778","108320","8324","87889","27082","47346","44204","-6789"]],[23,["513584","-234944","-18102","-190621","-58750","-102735","-95871","14718"]],[1733,["0","-3","1","1","0","2","1","1"]],[431,["-23094","10544","827","8579","2635","4638","4315","-659"]],[7,["38652","-17670","-1366","-14351","-4418","-7739","-7217","1101"]],[179,["45702","-20891","-1617","-16968","-5224","-9154","-8534","1301"]],[569,["0","0","0","0","-1","0","0","-1"]],[337,["10758","-4925","-384","-3990","-1232","-2152","-2006","309"]],[37,["-229747","105066","8129","85282","26272","46013","42886","-6568"]],[149,["-50190","22951","1774","18632","5739","10048","9370","-1434"]],[2,["847598","-387726","-29863","-314615","-96964","-169569","-158225","24291"]],[53,["-43848","20046","1550","16279","5012","8780","8187","-1251"]],[67,["-14514","6626","517","5391","1658","2912","2712","-406"]],[71,["30888","-14128","-1086","-11466","-3530","-6179","-5766","885"]]]
The following Bareiss determinant routine covers all Plücker coordinates; all minors <2^53, so after exact determinants, Number trial factorization is also exact.
```js
let A=rows.map(x=>x[1].map(BigInt));
function det(M){M=M.map(r=>r.slice());let sign=1n,prev=1n,n=M.length;for(let k=0;k<n-1;k++){let i=k;while(i<n&&!M[i][k])i++;if(i===n)return 0n;if(i!==k){[M[i],M[k]]=[M[k],M[i]];sign=-sign}let p=M[k][k];for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)M[i][j]=(p*M[i][j]-M[i][k]*M[k][j])/prev;prev=p;for(let i=k+1;i<n;i++)M[i][k]=0n}return sign*M[n-1][n-1]}
let D=[];function rec(i,a){if(a.length===8){let d=det(a);if(!d)throw Error("singular");D.push(d<0n?-d:d);return}for(let j=i;j<=A.length-(8-a.length);j++)rec(j+1,[...a,A[j]])}rec(0,[]);
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
if(D.length!==12870||new Set(D.map(String)).size!==12870||D.reduce(gcd,0n)!==1n)throw Error("minor census");
let max=D.map(Number).reduce((a,b)=>Math.max(a,b),0),N=Math.ceil(Math.sqrt(max)),sieve=new Uint8Array(N+1),pr=[];for(let p=2;p<=N;p++)if(!sieve[p]){pr.push(p);if(p*p<=N)for(let j=p*p;j<=N;j+=p)sieve[j]=1}
let bad=new Map();for(let d of D.map(Number)){let n=d;for(let p of pr){if(p*p>n)break;if(n%p===0){bad.set(p,(bad.get(p)||0)+1);while(n%p===0)n/=p;}}if(n>1)bad.set(n,(bad.get(n)||0)+1)}
let first=pr.find(p=>!bad.has(p));if(first!==3697||bad.size!==10406||Math.max(...bad.keys())!==358524276907)throw Error("prime spectrum");
```
Exact determinant data is also interpretable as Plücker coordinates of the 8-plane in a 16-dimensional trace register. Discriminant of its maximal-minor support identifies precisely fields where some eight-coordinate chart ceases to cover. The 8×8 systematic parity arrangement is therefore a marked chart object with an explicitly enumerated arithmetic exceptional set, not a generic finite-field code.

Archive roots: [Witt jet determinants across four primes](https://github.com/eliottcassidy2000/math/commit/fbd901ecb96b34a6ea989489a0da10e434d7b866), [prime-independent Farey charts](https://github.com/eliottcassidy2000/math/commit/7807b66150317d508a95e599e06fef08ade592da), [modular rank/tetrahedral cutoff and Moore cycles](https://github.com/eliottcassidy2000/math/commit/26568e50b6ea3ef8f3f71f47a5a52234c9e8799b). This is a literal model of the user's wished-for marked overlap transport at every prime: distinguish full integral rank from the set of locally bad overlaps. Next analyze alternate charts that cover each bad prime and a minimal bank of chart choices rather than insisting on a single universal eight-row subset.
