# Fixed-rank chord gaps and budgeted pruning at arbitrary scales

This extends the [adjacent quantiles](https://github.com/eliottcassidy2000/math/blob/074ee1c0c4d659f371274cf113fa35f5be9b40d0/research/chord-palindrome-exact-adjacent-gap-quantiles.md), [affine carry formula](https://github.com/eliottcassidy2000/math/blob/0957ebf16a6f92d330282a0883c37604a2a08eaa/research/chord-palindrome-pruning-binomial-rank-screen.md) and [fixed-scale component algorithm](https://github.com/eliottcassidy2000/math/blob/af152d735049445997201922c60f1684a009aca7/research/chord-palindrome-fixed-scale-linear-component-screen.md). Fix balanced length-2m half-words beginning in 1, sorted by binary address. The Hamilton score H reads the doubled palindrome and strictly decreases in this order; take gaps as positive drops. Write N=binom(2m−1,m−1).

## Count gaps joining ranks r apart

For r≥1, count every pair of words at lexicographic rank distance r with score gap ≤D. Take their longest common prefix P, length p, weight w. All balanced continuations lie in a single contiguous rank interval. In its two children, set h=2m−p−1, k=m−w, L=binom(h,k), R=binom(h,k−1). The low endpoint has exactly i words after it in the left child. The high endpoint has exactly j words before it in the right child. Thus i+j+1=r, 0≤i<L, 0≤j<R. For each (p,w,i), the two suffixes U,V are determined by ordinary within-child binomial unranking at indices L−1−i and j. Conversely every compatible P produces one pair of the stated rank distance. Longest common prefix gives uniqueness. There are O(m²r) templates and they are allocated only when both endpoints exist.

For p>1 put z=value(P after removing its leading 1) and d=z mod 2. The score gap H(PU)−H(PV) is Kz+C+2d with K≥6. To see this without performing r carries, telescope formally across the r adjacent gaps. Every interior comparison except the child boundary has a longer unchanged prefix P W with fixed nonempty W. Its stripped value is 2^|W| z+value(W) and its parities are fixed by W. The one child-boundary carry has unchanged prefix P, giving the only 2d. Each slope is positive and the boundary alone contributes at least 6. The same reasoning holds for dummy prefixes of length two irrespective of their balance: the tail interval has fixed weight, and the adjacent carry law itself does not use the balance of the prefix. Consequently C=H(10U)−H(10V), K=H(11U)−H(11V)−C−2, computed using just four short score evaluations. For p=1 use the single prefix 1 and evaluate directly.

For each p>1 template, D<C yields zero; otherwise start at floor((D−C)/K), decrement once if the parity term overshoots, and count z up to this bound of length p−1 and weight w−1. This is a binomial rank query; witness prefixes can be unranked. Runtime O(m³r) integer operations for a cumulative query including the initial templates, or O(m⁴r) for an exact quantile by bisection. The integers have O(m) bits for the nonempty rank distances 1≤r<N and thresholds within the score range. This is polynomial for fixed or polynomially bounded r, not a claim of polynomial dependence on log r. In particular r=2 counts every conflict created across exactly one omitted site; equivalently it counts consecutive triples whose outer scores are below the separation threshold. At m=6 the smallest such gap is 322, attained once, recovering the third-band seam without listing its addresses.

## Decide a deletion budget e, with no fixed-scale assumption

Given integer D as the required minimum separation, let A(D) count adjacent gaps strictly smaller than D. Any successful deletion set must hit every one of these edges, and one deletion can hit at most two. **Reject immediately if A(D)>2e.** Otherwise enumerate only these at most 2e adjacent edges with their named endpoints, using the adjacent binomial rank/unrank screen. A nonadjacent conflict must have *all* its intermediate adjacent gaps strictly smaller than D, since their positive sum is less than D. Hence all conflict-incident vertices belong to the listed endpoints; all other vertices can be kept. After sorting the distinct listed endpoints, keep the first and repeatedly keep the next score at least D away. The exchange argument replaces the first point of an optimal retained list by the first available point and inducts. For each greedy kept point, it and all following points skipped before the next keep form a clique; these disjoint cliques certify the exact number of deletions. Long gaps between blocks prevent any interaction. The edge count by itself is only a rejection test; a three-vertex chord seam can still need two deletions despite its adjacent edges sharing an endpoint.

The decision costs O(m³+em) integer operations (at most 4e named endpoints, and log e=O(m) for 0≤e<N). When 0≤e≤N−2, bisection over the O(m)-bit gap range gives the optimal minimum separation in O(m⁴+em²), and a retained-set certificate specified by its deleted addresses. This applies even when D is not restricted to a fixed multiple of the first gap; complexity is parameterized by deletion budget, not threshold scale. At e≥N−1 the minimum pairwise separation is vacuous and no finite maximum is asserted.

The distinction is analogous to the marked circle/wedge work: linear order can safely split comparisons only at a gap known to be large, not at an erased intermediate label. These are exact statements about the chord-palindrome code, not coverage of all integers by Hamilton counts or a result on the Gauss circle or Collatz conjectures.

## Replay

JavaScript with exact integers: comparison against direct enumeration checks 1,011 rank-gap queries on 104,946 ordered low/high pairs and 933 budget/threshold queries. The direct replay stops at m=8 for rank gaps and m=7 for deletion checks; it is not the proposed large-instance algorithm.

```js
const B=Array.from({length:81},(_,n)=>Array(n+1).fill(0n));
for(let n=0;n<B.length;n++)for(let k=0;k<=n;k++)B[n][k]=k===0||k===n?1n:B[n-1][k-1]+B[n-1][k];
const choose=(n,k)=>k<0||k>n?0n:B[n][k];
function unrank(n,k,j){let s="";for(;n>0;n--){const a=choose(n-1,k);if(j<a)s+="0";else{s+="1";j-=a;k--}}return s;}
function rank(n,k,U){
 if(U<0n)return 0n;
 if(U>=(1n<<BigInt(n))-1n)return choose(n,k);
 let ans=0n;
 for(let i=n-1;i>=0;i--)if((U>>BigInt(i))&1n){ans+=choose(i,k);k--;}
 return ans+BigInt(k===0);
}
function H(s){let a=0n,h=0n,p=0n;for(const x of s+[...s].reverse().join("")){const b=BigInt(x);if(!b)h+=a+p;a=2n*a+b;p=b;}return h;}
function templates(m,r){
 const T=[];
 for(let p=1;p<=2*m-2;p++)for(let w=1;w<=Math.min(p,m);w++){
  const h=2*m-p-1,k=m-w,A=choose(h,k),E=choose(h,k-1);
  for(let i=0n;i<r&&i<A;i++){
   const j=r-1n-i;if(j>=E)continue;
   const u="0"+unrank(h,k,A-1n-i),v="1"+unrank(h,k-1,j);
   const drop=P=>H(P+u)-H(P+v);
   if(p===1)T.push([p,w,0n,drop("1"),u,v]);
   else{const C=drop("10"),K=drop("11")-C-2n;if(K<6n)throw Error("bad slope");T.push([p,w,K,C,u,v]);}
  }
 }
 return T;
}
function count(T,D){let a=0n;for(const [p,w,K,C] of T){
 if(C>D)continue;
 if(p===1){a++;continue;}
 let x=(D-C)/K;if(K*x+C+2n*(x&1n)>D)x--;
 a+=rank(p-1,w-1,x);
 }return a;
}
function* words(n,k,s=""){if(n===0){if(k===0)yield s;return;}if(n>k)yield*words(n-1,k,s+"0");if(k>0)yield*words(n-1,k-1,s+"1");}
let tests=0, pairs=0;
for(let m=2;m<=8;m++){
 const s=[...words(2*m-1,m-1)].map(t=>H("1"+t)),N=s.length;
 for(let r=1;r<=Math.min(12,N-1);r++){
  const g=s.slice(r).map((x,i)=>s[i]-x).sort((a,b)=>a<b?-1:a>b?1:0),T=templates(m,BigInt(r));pairs+=g.length;
  for(const i of new Set([0,1,Math.floor(g.length/3),Math.floor(g.length/2),g.length-1].filter(i=>i<g.length))){
   for(const D of [g[i]-1n,g[i],g[i]+1n]){
    const e=BigInt(g.filter(x=>x<=D).length);if(count(T,D)!==e)throw [m,r,String(D)];tests++;
   }
  }
  if(m===6&&r===2){const D=21n*(1n<<BigInt(m-2))-14n;text({m,r,D:String(D),countAt:String(count(T,D)),countBefore:String(count(T,D-1n)),minimum:String(g[0]),multiplicity:String(count(T,g[0]))});}
 }
}
text({tests,pairs});
function ok(m,e,D,T){
 const E=count(T,D-1n);
 if(E>2n*BigInt(e))return false;
 const W=new Set();
 for(const row of T){
  const [p,w,K,C,u,v]=row, N=count([row],D-1n);
  for(let j=0n;j<N;j++){
   const L="1"+unrank(p-1,w-1,j);W.add(L+u);W.add(L+v);
  }
 }
 const z=[...W].sort().map(H);let last=null,del=0;
 for(const x of z){if(last===null||last-x>=D)last=x;else del++;}
 return del<=e;
}
let pruneTests=0;
for(let m=2;m<=7;m++){
 const z=[...words(2*m-1,m-1)].map(x=>H("1"+x)),T=templates(m,1n);
 const D0=z.slice(1).map((x,i)=>z[i]-x).sort((a,b)=>a<b?-1:a>b?1:0);
 for(let k=0;k<D0.length;k+=Math.max(1,Math.floor(D0.length/17)))for(const D of [D0[k],D0[k]+1n]){
  let last=z[0],del=0;for(const x of z.slice(1))if(last-x>=D)last=x;else del++;
  for(const e of new Set([0,1,4,Math.max(0,del-1),del,del+1])){if(ok(m,e,D,T)!==(del<=e))throw [m,e,String(D)];pruneTests++;}
 }
}
text({pruneTests});
```
