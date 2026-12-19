# Sharp numerical localization of the first Rule 126 transport cap and its tight windows

[The endpoint reserve criterion](https://github.com/eliottcassidy2000/math/blob/aa9664c96af377c957e62369940e5c11536c1635/research/euler-rule126-endpoint-grid-certificates-converge.md) and [the first-cap stationary bounds](https://github.com/eliottcassidy2000/math/blob/6bcc4b70ae3edae5a277964dc287d1a0f6d54926/research/rule126-stationary-frontier-first-cap-certified-value.md) do not require locating the critical prefixes. Here is an exact location bracket. The limiting first feasible rightward cap b₀ satisfies

    38356607939 / 2^38 < b₀ ≤ 38356607940 / 2^38,

i.e. from about 0.1395405267940 to 0.1395405267977. Every nonempty tight window starts in the three adjacent level-38 cells with indices

    117958950365, 117958950366, 117958950367.

In particular all tight windows overlap, and their union is one interval. The start lies between about 0.4291321615347 and 0.4291321615456; no stationary reserve can occupy the open interval

    (117958950368, 156315558304) / 2^38.

Every point forbidden by a tight window lies inside the slightly larger interval

    [117958950365, 156315558308] / 2^38.

These facts do **not** assert that there is only one tight starting point. They localize its entire possible set, and force a single excluded interval for the stationary reserve.

## Adaptive dyadic comparison

Use the marked nonatomic source and target CDFs A,B from [the exact Perron calculation](https://github.com/eliottcassidy2000/math/blob/8db407e0181bb320db801e5160e7ad45837aa19a/research/rule126-bottleneck-column-transport-certified-limit.md). For a dyadic cell [x,y] of potential starting positions and a candidate cap b, if x+b≥1 the comparison is automatic. Otherwise the inequality B(x+b)≥A(y) certifies every start in the cell. Any midpoint h with B(h+b)<A(h) directly disproves the cap. Splitting only the unresolved cells gives the upper cap certificate down to level 39. The lower-cap certificate is a failing midpoint at depth 36. All comparisons use exact quadratic values in a common dyadic resolution: there is no floating-point prefix arithmetic or approximation of the CDFs in this test.

To localize *tight* starts, run the same cell pruning using the strict inequality B(x+b_L)>A(y) at the already certified lower cap b_L. Such a cell contains no tight start at b₀. A start for which the target prefix is clamped at 1 cannot be tight unless the source prefix is also 1; that only gives the empty window at x=1. After 38 subdivision levels the only remaining cells are the three listed above. A nonempty tight window exists: the two continuous strictly increasing CDFs have continuous quantiles, whose displacement attains its positive maximum. Every admissible tight start is within the three-cell envelope, vastly shorter than b₀, so their length-b₀ windows intersect each other. Their common interior contains the smaller forbidden interval displayed above.

## Reproduction

Use the JavaScript of the [exact Perron note](https://github.com/eliottcassidy2000/math/blob/8db407e0181bb320db801e5160e7ad45837aa19a/research/rule126-bottleneck-column-transport-certified-limit.md) up to but excluding `let U=[cross]`. It supplies exact integer-pair arithmetic in Q(sqrt(17)), the normalized left Perron row, and both marked terminal columns. The comparisons at mixed prefix resolutions always lift both positions to the same denominator. In particular, numerator bits are read by arithmetic division, not 32-bit shifts.

~~~js
(function(){
const sub=(a,b)=>a.map((x,i)=>x-b[i]),zero=[0n,0n];
function Tsum(x){return E.map(row=>row.reduce((s,[,j])=>s+x[j],0n));}
function pref(k,X,a){
 const N=2**k;
 if(a<=0)return zero;
 if(a>=N){let v=X;for(let j=0;j<k;j++)v=Tsum(v);return sum(v);}
 let v=X,w=S.map(()=>0n);
 for(let j=k-1;j>=0;j--){
  const b=Math.floor(a/2**j)%2;
  if(b){const q=T(v,0);w=Tsum(w).map((x,i)=>x+q[i]);}else w=Tsum(w);
  v=T(v,b);
 }
 return sum(w);
}


const bits=38, l=38356607939, u=38356607940;
function test(b,depth=45){
 let Q=[0],cacheA=new Map(),cacheB=new Map(),checks=0;
 function z(v,d,x,cache){const k=[d,x].join();if(!cache.has(k))cache.set(k,pref(d,v,x));return cache.get(k);}
 for(let k=0;k<=depth;k++){
  const j=Math.max(k+1,bits),step=2**(j-k),m=b*2**(j-bits),N=2**j, U=[];
  for(let p of Q){
   const x=p*step,y=(p+1)*step; if(x+m>=N)continue;
   const l=z(panel,j,x+m,cacheB),r=z(cross,j,y,cacheA);checks++;
   if(sign(sub(l,r))>=0)continue;
   const h=(x+y)/2;
   if(h+m<N&&sign(sub(z(panel,j,h+m,cacheB),z(cross,j,h,cacheA)))<0)return ["lower",checks,k,p];
   U.push(p);
  }
  if(!U.length)return ["upper",checks,k];
  Q=U.flatMap(p=>[2*p,2*p+1]);
 }
 return ["?",checks,Q.length];
}

const tests=[test(l),test(u)];
if(JSON.stringify(tests)!=='[["lower",346,36,29489737591],["upper",362,39]]')
 throw Error("cap bracket");
let Q=[0], R=[];
for(let k=0;k<=38;k++){
 const j=Math.max(k,38), step=2**(j-k), b=38356607939*2**(j-38);
 const U=[],memoA=new Map(),memoB=new Map();
 function F(X,a,M){if(!M.has(a))M.set(a,pref(j,X,a));return M.get(a);}
 for(let i of Q){
  if(i*step+b>=2**j)continue;
  const a=F(cross,(i+1)*step,memoA),c=F(panel,i*step+b,memoB);
  if(sign(sub(c,a))<=0)U.push(i);
 }
 R.push([k,U.length,U[0],U.at(-1),U]);
 Q=U.flatMap(i=>[2*i,2*i+1]);
}

if(Q.length!==6||String(R.at(-1)[4])!=="117958950365,117958950366,117958950367")
 throw Error("tight start region");
})();
~~~

This is a location certificate for finite-state Rule 126 limiting measures, not an assertion about a Rule 30 prize or the exact algebraic value of b₀.
