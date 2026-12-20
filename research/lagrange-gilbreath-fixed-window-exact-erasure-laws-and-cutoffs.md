# Exact erasure laws and cutoff frontiers for six fixed prime windows

[Cauchy's three-erasure result](https://github.com/eliottcassidy2000/math/blob/c6ffaee9b327196e0696aa0a30c4ebb295aa7768/research/cauchy-gilbreath-fixed-start-three-erasures-one-waiver.md) determines which of these six fixed consecutive-prime windows can guarantee at most one unresolved hole, and minimizes period where feasible. Here I keep the same actual windows and divisibility reports, but compute both the minimum cutoff for general waiver budgets and the entire unresolved-hole law under a uniform random erasure set. No probabilistic independence of holes is assumed. This is fixed-start arithmetic, not a conjecture or estimate about prime occurrence.

## Exact three-erasure law using all reporters

These are counts of *distinct sets of three erased prime reports*, not counts of hole pairs. Each row sums to the binomial coefficient of the reporter count choose three.

| Starting prime | Odd reporters | 0 unresolved | 1 unresolved | 2 unresolved |
| ---: | ---: | ---: | ---: | ---: |
| 456792191 | 76 | 69700 | 597 | 3 |
| 4771759919 | 80 | 81680 | 480 | 0 |
| 591027781433 | 103 | 176133 | 717 | 1 |
| 1311466727 | 78 | 75685 | 391 | 0 |
| 5658477233 | 61 | 35630 | 360 | 0 |
| 4034348767 | 56 | 27230 | 489 | 1 |

No set hides three holes. At 591,027,781,433 the three erased reports in the unique double failure are exactly the union for offsets +44 and +86 from Cauchy's result. Disappearance of the worst-case guarantee therefore happens at one set out of 176,851, not at a generic three-erasure pattern.

### Generating function

For a fixed reporter bank, divide reports into shared reports S and disjoint private groups P_i, one for each hole i. Fix exactly the erased shared subset B⊆S. Hole i can be unresolved only if its entire shared set S_i is in B. Then it is unresolved exactly when *every* private report on it is erased. Therefore its contribution, marking each erased report with x and each unresolved hole with y, is

    G_i(x,y) = (1+x)^|P_i| + 1[S_i⊆B] (y−1)x^|P_i|.

The full generating function is sum over B of x^|B| prod_i G_i(x,y). Reading [x^e y^j] gives the exact law's numerator. Empty private lists are allowed and cause no ambiguity. For weighted erasure sets, replace private factors by prod_(p in P_i)(1+w_p x), the correction monomial by x^|P_i| prod_(p in P_i)w_p, and similarly weight each erased shared report. Thus even nonuniform report weights are compatible with the same factoring, before conditioning on the total erased count.

## Worst-case cutoff for all waiver budgets

Let g(k) be the minimum number of reports that must be erased to hide **at least k** holes. For each B⊆S consider only holes with S_i⊆B; then add the k smallest private group sizes among those holes to |B|. Minimize this across B. It gives the entire function g at once by taking successive partial sums. Indeed any erasure set that hides k holes pays at least this much for its own shared part; conversely erase B and all private reports of the chosen k holes. For example on the nine-run g(1),...,g(8) = 2,3,5,6,8,10,11,13 with all reporters.

To find the smallest cutoff allowing at most b unresolved after e erasures, restrict the reporter lists to each increasing cutoff prime and ask if g(b+1)>e. This is exact for feasibility because keeping all reports below a cutoff cannot hurt. This does not minimize the product among feasible banks. For three erasures the cutoff rows for b=1,...,5 are:

| Starting prime | b=1 | b=2 | b=3 | b=4 | b=5 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 456792191 | impossible | 152264093 | 152264083 | 14735233 | 10663 |
| 4771759919 | 1590586663 | 681679997 | 227226667 | 45445333 | 39409 |
| 591027781433 | impossible | 84432540211 | 65669753497 | 446733017 | 334177 |
| 1311466727 | 145718527 | 52458671 | 37470479 | 4093 | 3407 |
| 5658477233 | 1131695447 | 138011641 | 17839 | 5927 | 1987 |
| 4034348767 | impossible | 806869757 | 212334149 | 53629 | 25759 |

Contrast [Euclid's two-erasure product frontiers](https://github.com/eliottcassidy2000/abstract-structures/blob/92a984f045276bbfba33a0d8fe5aaa98a310930c/abstract-concepts/gilbreath-two-erasure-arbitrary-waiver-frontier.md): here the nine-run's three-erasure cutoff first reaches 334,177 at five waivers. The general computation enumerates subsets only on the shared part (at most eleven reports here), not all subsets of the full bank.

## Standalone replay
~~~js
function test(){
 const A=[[456792191,"45154515673"],[4771759919,"64272427246"],[591027781433,"765154515673"],[1311466727,"373215181518"],[5658477233,"345154515"],[4034348767,"515451545"]];
 const factor=v=>{const L=[];for(let d=3;d*d<=v;d+=2)if(v%d===0){L.push(d);do v/=d;while(v%d===0);}if(v>1)L.push(v);return L;};
 return A.map(([n,w])=>{const Z=[0];for(const x of w)Z.push(Z.at(-1)+2*Number(x));const H=Array.from({length:Z.at(-1)/2-1},(_,i)=>2*i+2).filter(x=>!Z.includes(x));if(Z.some(h=>String(factor(n+h))!==String(n+h)))throw Error("marked");return {n,H,Q:H.map(h=>{const a=factor(n+h);if(a.includes(n+h))throw Error("skipped");return a;})};});
}
function frontier(Q){
const U=[...new Set(Q.flat())],S=U.filter(p=>Q.filter(P=>P.includes(p)).length>1);
const W=Q.map(P=>({r:P.filter(p=>!S.includes(p)).length,m:P.reduce((a,p)=>S.includes(p)?a|1<<S.indexOf(p):a,0)})).sort((a,b)=>a.r-b.r);
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const g=Array(Q.length+1).fill(Infinity);g[0]=0;
for(let B=0;B<(1<<S.length);B++){let sum=pc(B),len=0;for(const {r,m} of W)if((B&m)===m){sum+=r;len++;g[len]=Math.min(g[len],sum);}}
return {M:U.length,shared:S.length,g};
}
function exact(Q,e){
const U=[...new Set(Q.flat())],S=U.filter(p=>Q.filter(P=>P.includes(p)).length>1);
const W=Q.map(P=>({r:P.filter(p=>!S.includes(p)).length,m:P.reduce((a,p)=>S.includes(p)?a|1<<S.indexOf(p):a,0)}));
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const bin=(n,k)=>{let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n+1-j)/BigInt(j);return x;};
const out=Array(Q.length+1).fill(0n);
for(let B=0;B<(1<<S.length);B++){const b=pc(B);if(b>e)continue;let A=Array.from({length:e+1},()=>Array(Q.length+1).fill(0n));A[b][0]=1n;
for(let i=0;i<W.length;i++){const {r,m}=W[i],can=(B&m)===m,Y=Array.from({length:e+1},()=>Array(Q.length+1).fill(0n));for(let k=b;k<=e;k++)for(let l=0;l<=i;l++)if(A[k][l])for(let s=0;s<=r&&k+s<=e;s++)Y[k+s][l+Number(can&&s===r)]+=A[k][l]*bin(r,s);A=Y;}
for(let l=0;l<=Q.length;l++)out[l]+=A[e][l];}
if(out.reduce((a,b)=>a+b,0n)!==bin(U.length,e))throw Error("mass");
return out.map(String);
}
function cut(Q,maxe=6,maxw=6){let C=Array.from({length:maxe+1},()=>Array(maxw+1).fill(null));for(const t of [...new Set(Q.flat())].sort((a,b)=>a-b)){const g=F(Q.map(L=>L.filter(x=>x<=t))).g;for(let e=0;e<=maxe;e++)for(let b=0;b<=maxw;b++)if(C[e][b]===null&&g[b+1]>e)C[e][b]=t;}return C;}
const expected=[
 ["69700","597","3"],["81680","480","0"],["176133","717","1"],
 ["75685","391","0"],["35630","360","0"],["27230","489","1"]];
let count=0;
for(const o of test()){
 const F=frontier(o.Q), L=exact(o.Q,3), C=cut(o.Q);
 if(String(L.slice(0,3))!==String(expected[count++])||L.slice(3).some(x=>x!=="0"))throw Error("law");
 console.log(o.n,F,C,L.slice(0,3));
}
~~~
