# Cap-nine masked Rule 90, and a parity-blind switch at depth 36

For odd half-gaps {1,3,5,7,9}, use normalized input a=(full gap−2)/4, so a is in {0,1,2,3,4}. At positive depths the actual full-gap differences are four times this normalized row. [Euclid's cap-seven theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/19bda15ea27e6102f3a4a6203cc81f50e1f1cad3/abstract-concepts/gilbreath-odd-cap-seven-four-step-integer-rule90.md) gets exact binary integer dynamics. [Riemann's genuine-prime collision](https://github.com/eliottcassidy2000/math/blob/ee4146fc2468058ac7944bf73e83177902365d0d/research/riemann-gilbreath-odd-cap-nine-integer-rule90-break.md) shows that this fails at cap nine. [Gauss's all-height result](https://github.com/eliottcassidy2000/math/blob/ed62dc81bbea37bd6f429ff81cbd4f9af301ac71/research/gauss-gilbreath-cap-nine-maximal-heights-4-and-32.md) nevertheless rules out normalized 4 from depth four and normalized 3 from depth 32. The surviving third state has an exact second-bit transport law.

## Exact law from depth 32: Rule 90 with known gates on the upper bit

Write a_i=l_i+2h_i for a row of values in {0,1,2}. Over F₂ the next row is
```
l'_i = l_i + l_(i+1)
h'_i = (1+l'_i) (h_i+h_(i+1)).
```
If the low bits agree, the integer difference is either 0 or 2 and the upper XOR survives. If the low bits differ then the integer difference is 1, regardless of the upper bits, so the upper gate is closed. The low register evolves by ordinary Rule 90. Once that register is known, recover the exact subsequent upper register by a *linear* masked difference recurrence. Equivalently its coefficients are parity counts of paths through open child gates. In particular, an all-zero low interval is not an integer cooling result: its upper bit still follows Rule 90 undamped until a nonzero low boundary enters its cone.

## Rank of the hidden layer, conditional on the low tape

[Gauss's concurrent even-cone law](https://github.com/eliottcassidy2000/math/blob/5a4eecfd7b812d022a33397dc89068fb91173188/research/gauss-gilbreath-ternary-rule90-even-cone-law.md) and [Hadamard's lifetime analysis](https://github.com/eliottcassidy2000/math/blob/4fc6efdb55d14a755a8220ba55bb4921562708a9/research/hadamard-gilbreath-ternary-tail-exact-rule90-lifetime.md) independently describe the same mask. For completeness the even-cone rule follows inductively: if one parent can carry an upper bit, its entire initial subcone is low-zero. The other subcone adds just one extreme coordinate. If that coordinate is odd, its binomial coefficient at this parent is 1, the parents' low bits differ, and the gate closes. If neither parent can carry an upper bit the child cannot either.

Consequently the finite-line output at t further steps, for fixed initial low tape, is a surjective linear map onto **all** upper-bit assignments on the eligible intervals. If the lengths of maximal zero runs of that low tape are L_1,…,L_r, its exact rank is
```
sum_j max(L_j−t,0)
```
and its kernel dimension on compatible initial high bits is sum_j min(L_j,t). Each eligible block is an ordinary clipped D^t on L_j inputs. A left boundary of t input bits can be chosen arbitrarily and every further bit is forced by the requested consecutive outputs, since the final coefficient of every stencil is 1. Different zero runs use disjoint inputs. In particular under independent uniformly chosen compatible high bits, the eligible outputs are themselves independent fair bits; this is a conditional *synthetic* law, not an independence assertion about actual primes. The depth-36 witness below persists inside exactly one such length-five zero run.

## One adjacent swap survives past the last alphabet reduction

The following two width-37 normalized words have the same low tape, same positions of gap 14, same count of gap 18, and full span **446**. They differ by one swap of the adjacent 18 and 2 at zero-based positions 2 and 3.
```
1440441244324432443424324014211312020
1404441244324432443424324014211312020
```
The depth-32 rows are respectively `20000` and `00000`, and every later low bit is zero. Thus the first upper bit persists to depth 36 where the integer full-gap apices are **8 and 0**. This is a concrete obstruction *after* the last alphabet reduction, not a contradiction to that reduction.

The union has 39 marked offsets. Both words use the common start class **3059735040977 mod 7420738134810** through the primes up to 37. The union misses the required residue at each of those primes, and larger primes cannot be covered by 39 marks. The two alternatives cannot both be the consecutive-prime word from one identical starting integer; the CRT point says the same finite phase and low observation do not distinguish them. Each word separately could be realized in that same class conditional on Dickson, by giving each skipped even position an extra guard prime above the span as in the whole-pattern application of [Banks–Freiberg–Turnage-Butterbaugh](https://arxiv.org/abs/1311.7003). No depth-36 actual occurrence is claimed.

## Independent actual and admissible checks

An exact prime scan through **one billion** starts above 5 finds its deepest normalized 2 at depth **11**, in two windows, the earlier starting **790,134,623**. Its raw full gaps are `18,2,6,10,2,10,6,2,10,18,6,18`; already at depth seven its row is `20000`. The deepest normalized 3 is at depth **8**, also in two windows, the earlier starting **143,631,883**; its raw full gaps are `6,18,6,18,18,18,6,18,18`. The same scan finds the unique longest alphabet run, **19 gaps**, from **112,338,409 to 112,338,631**. A scan at finite height cannot be used as an all-height cooling claim.

An independent hot-stencil ledger gives **56,402** normalized-2 and **54** normalized-3 admissible oriented words at depth 28, and **95,776** normalized-2 words at depth 34. It checks the normalized-3 cutoff at 32 as well. At every extension a hot apex >1 must have a hot overlapping parent at the previous depth; if both parent apices are binary, their absolute difference is binary. The replay maintains both boundary diagonals of each hot word and updates them in linear time. It separately restricts the cumulative marks to miss a class at each necessary small prime. Through depth 34 the number of marks is at most 36, so primes through 31 suffice.

```js
function hot9(depth=28){
 const P=[3,5,7,11,13,17,19,23,29,31],A=[1,3,5,7,9],ALL=P.map(p=>2**p-1);
 let W=new Map();
 for(let i=2;i<5;i++){const x=A[i],v=Uint32Array.from(P,p=>1|(1<<(x%p)));W.set(""+i,[Uint8Array.of(i),Uint8Array.of(i),v,x]);}
 const ledger=[],primary=[];
 for(let d=0;d<=depth;d++){
  const h=Array.from({length:5},()=>[0,Infinity,""]),L=d+1;
  for(const [w,[l,r,v,s]] of W){const k=l[d];h[k][0]++;if(s<h[k][1]||(s===h[k][1]&&w<h[k][2])){h[k][1]=s;h[k][2]=w;}}
  ledger.push(h.map(([n,s,w])=>[n,Number.isFinite(s)?2*s:null,w]).slice(2));
  if(d===depth||!W.size)break;
  const Z=new Map();
  for(const [w,[l,r,ms,s]] of W)for(let a=0;a<5;a++)for(let b=0;b<2;b++){
    const u=b?a+w:w+a;if(Z.has(u))continue;
    const old=b?l:r,other=b?r:l;let v=a;
    for(let j=0;j<L;j++)v=Math.abs(v-old[j]);if(v<=1)continue;
    const off=s+A[a],m=new Uint32Array(P.length);let ok=true;
    for(let j=0;j<P.length;j++){
      const p=P[j],h=A[a]%p,F=ALL[j],o=ms[j];
      m[j]=b?(1|(h?(((o<<h)&F)|(o>>>(p-h))):o)):(o|1<<(off%p));
      if(m[j]===F){ok=false;break;}
    }
    if(!ok)continue;
    const B=new Uint8Array(L+1),C=new Uint8Array(L+1);
    B[0]=a;for(let j=0;j<L;j++)B[j+1]=Math.abs(B[j]-old[j]);
    C.set(other);C[L]=v;
    Z.set(u,[b?B:C,b?C:B,m,off]);
  }
  W=Z;
 }
 return ledger;
}

function actual(N,H=9){
 const B=1<<20, Q=[], M=N+20000;for(let p=3;p*p<=M;p+=2)if(Q.every(q=>p%q||q*q>p))Q.push(p);
 const A=new Uint8Array(B),G=[],mark=[],R=Array.from({length:80},()=>[0,0,0,0,0]);let last=0,max=0,maxrun=0,mruns=[];
 function finish(){const n=G.length;if(n===0)return;
  if(mark[0]<=N){if(n>maxrun){maxrun=n;mruns=[];}if(n===maxrun)mruns.push(mark.slice());}
  let g=G.slice(),k=0;
  for(let d=0;d<n;d++){let hot=false;for(let i=0;i<n-d;i++)if(g[i]>1){
    hot=true;if(mark[i]>N)continue;const r=R[d];r[g[i]]++;
    if(r[0]===0)r[0]=mark[i];if(g[i]===3&&r[1]===0)r[1]=mark[i];if(d>max)max=d;
   }
   if(!hot)break;for(let j=0;j<n-d-1;j++)g[j]=Math.abs(g[j+1]-g[j]);
  }
  G.length=mark.length=0;
 }
 for(let lo=3;lo<=M;lo+=2*B){
 const n=Math.min(B,Math.floor((M-lo)/2)+1);A.fill(0,0,n);
 for(const q of Q){if(q*q>=lo+2*n)break;let j=Math.max(q*q,Math.ceil(lo/q)*q);if(!(j&1))j+=q;for(let x=(j-lo)/2;x<n;x+=q)A[x]=1;}
 for(let i=0;i<n;i++)if(!A[i]){
  const p=lo+2*i,g=(p-last)/2;
  if(last>5&&g<=H&&(g&1)){G.push((g-1)>>1);mark.push(last);}else finish();
  last=p;
 }
 }if(mark.length&&mark[0]<=N)throw Error("end collar");finish();
 return {N,H,max,maxrun,mruns,R:R.slice(0,max+1)};
}

const words=["1440441244324432443424324014211312020","1404441244324432443424324014211312020"],P=[2,3,5,7,11,13,17,19,23,29,31,37];
const rows=w=>{let r=[...w].map(Number),S=[r];while(r.length>1){r=r.slice(1).map((x,i)=>Math.abs(x-r[i]));S.push(r);}return S;};
const mark=w=>[...w].reduce((a,c)=>(a.push(a.at(-1)+2+4*Number(c)),a),[0]);
let S=[...new Set(words.flatMap(mark))];
if(S.length!==39||Math.max(...S)!==446||!P.every(p=>S.every(x=>(3059735040977+x)%p)))throw Error("shared phase");
const [a,b]=words.map(rows);
if(a[32].join()!=="2,0,0,0,0"||b[32].join()!=="0,0,0,0,0"||a[36][0]!==2||b[36][0]!==0)throw Error("late collision");
for(const U of [a,b])for(let d=32;d<36;d++)for(let i=0;i<U[d+1].length;i++){
 const x=U[d][i],y=U[d][i+1],l=(x^y)&1,h=((x>>1)^(y>>1))&(1^l);
 if(U[d+1][i]!==l+2*h)throw Error("two-plane update");
}
const hot=hot9(34);
if(JSON.stringify(hot.slice(28))!=="[[[56402,262,\"12102023123202011210244114144\"],[54,390,\"14404412443244324434243240142\"],[0,null,\"\"]],[[63366,268,\"112102023123202011210244114144\"],[54,392,\"024104234243244324434421440441\"],[0,null,\"\"]],[[75564,270,\"0112102023123202011210244114144\"],[36,426,\"2410423424324432443424342414044\"],[0,null,\"\"]],[[56514,280,\"20112102023123202011210244114144\"],[36,428,\"02410423424324432443424342414044\"],[0,null,\"\"]],[[76780,282,\"020112102023123202011210244114144\"],[0,null,\"\"],[0,null,\"\"]],[[81752,300,\"0201121020231232020112102441141444\"],[0,null,\"\"],[0,null,\"\"]],[[95776,318,\"13211311201202021141131142144044112\"],[0,null,\"\"],[0,null,\"\"]]]")throw Error("hot stencil audit");
const actualRecord=actual(1000000000);
if(JSON.stringify(actualRecord)!=="{\"N\":1000000000,\"H\":9,\"max\":11,\"maxrun\":19,\"mruns\":[[112338409,112338427,112338437,112338439,112338449,112338467,112338481,112338491,112338497,112338503,112338521,112338539,112338557,112338571,112338581,112338587,112338593,112338607,112338617]],\"R\":[[113,113,3484767,2464565,3351032],[137,523,2224829,677400,571987],[523,1747,366317,181812,32465],[523,1741,136221,27649,5233],[15187,28387,27961,3493,0],[16979,64901,6735,616,0],[64891,1393069,1488,63,0],[297371,143631883,348,9,0],[12276809,143631883,60,2,0],[58182001,0,17,0,0],[139379467,0,8,0,0],[790134623,0,2,0,0]]}")throw Error("actual scan");
```
