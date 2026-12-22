# Equal unipotent cycle index but different prime tournament count: the singleton Jordan-block readout

This extends [Riemann's square-zero marked recursion](https://github.com/eliottcassidy2000/math/blob/bb3ce00a175b33d706bf81453ab3a3f102775d08/research/riemann-a000568-square-zero-unipotent-marked-prime-recursion.md) and [the regular p-group center/Frattini leading law](https://github.com/eliottcassidy2000/math/blob/3883023ebe0e8f93c8bf62cbbb03d9e8be3c9941/research/a000568-odd-pgroup-decomposable-asymptotic-center-frattini.md) to arbitrary cyclic unipotent marks. For the order-p regime we can read an additional Jordan invariant *asymptotically exactly* from the otherwise cycle-index-indistinguishable prime-board counts.

Let p be odd, V=F_p^d, T=I+N unipotent of Jordan partition lambda. Study Cayley tournaments on V invariant under T. A connection set chooses one of each pair ±v, with choice constant on T-orbits. Since T has odd order, no nonzero orbit is its negative. If o=p^h is its order (least p-power >=largest Jordan block), the number O of vector orbits including zero is

    O=(1/o) sum_{j=0}^{o-1} p^{sum_{t in lambda} min(t,p^{v_p(j)})},
    
where j=0 has exponent d. Thus B(lambda)=2^((O-1)/2).

## Exact arbitrary-Jordan recursion

For each proper nonzero N-stable subspace K let alpha, gamma be the Jordan types of N restricted to K and induced on V/K. Then

    P(lambda)=B(lambda)-sum_K B(alpha) P(gamma).

Proof of the module mechanism: a smallest nontrivial module M in a regular Cayley tournament cannot have size two (the pair would have unequal outdegrees), so it has size >=3. Two distinct intersecting translates of M would have a smaller nontrivial intersection or difference. Both are modules: for a difference M minus L and a point in the intersection, use a point in L minus M to establish uniform orientation by both module properties. Thus all translates of M are disjoint or equal. Translating to contain zero gives an additive subgroup, hence F_p-linear subspace; its T-image must coincide by minimality and containment of zero. Moreover two nonnested additive subgroup modules K,L cannot coexist: choose k in K minus L, l in L minus K. Their module properties give s(l)=s(l-k)=-s(k); replace k by -k to obtain the contradiction. Therefore proper subgroup modules are a chain. Its largest proper one is marked and T-stable, the quotient must be prime by the same smallest-module argument, and the arbitrary inner board can be substituted in every coset. This is an exact disjoint count.

Compute restriction and quotient Jordan ranks by enumerating stable RREF row spaces. Restriction ranks are ranks of N^j applied to basis rows; quotient ranks are ranks of projected im(N^j). This yields a finite recurrence for every Jordan partition, rather than enumerating 2^((O-1)/2) boards. It is the direct extension of the square-zero state system, with all Jordan types retained.

## Same elementwise cycle index: exact divergent prime counts

When the largest block <=p and N nonzero, T has order p and all nonidentity powers have exactly p^k fixed vectors, where k=dim ker N is the number of blocks. The linear cyclic marks therefore have the same elementwise cycle index at fixed d,k. The full affine group has a slightly stronger but still incomplete inventory, as follows. Let t be the number of size-p Jordan blocks. For a nontranslation affine element x↦T^j x+a, j≠0, its p-th power is translation by N^(p−1)a, since the powers T^j run through the cyclic group and Σ_l T^l=N^(p−1). Hence per j there are p^(d−k) elements with p^k fixed vertices and all remaining cycles of length p, p^(d−t)−p^(d−k) fixed-point-free elements of period p, and p^d−p^(d−t) elements whose cycles all have length p². The first class follows from a∈im N; the order-p class is ker N^(p−1). Pure translations have fixed inventory independent of N. Consequently even the WHOLE affine action cycle index is determined by d,k,t. In the p=5 example (3,1) versus (2,2), t=0 for both, so the prime-board difference survives that stronger comparison. At p=3 the table compares linear cyclic marks only where t differs.

In particular O=p^(d-1)+(p-1)p^(k-1). The first finite differences (D=B-P) are:

| p | lambda | lambda' | O | D(lambda) | D(lambda') |
|---|---|---|---:|---:|---:|
|3|3,1|2,2|33|736|1600|
|3|3,1,1|2,2,1|99|19873280|69294080|
|3|3,2,1|2,2,2|261|9323858466183040|29273396736097024|
|3|3,1,1,1|2,2,1,1|297|590383626151986732544|2361264288631095546880|
|5|3,1|2,2|145|34141696|216925696|
|5|4,1|3,2|645|38516801625905604603904|226673591177775582306304|
|5|3,1,1|2,2,1|725|41538374869411915197156589985787904|249230249210652650232328375430139904|

RREF replay covers every partition in d<=6 over F3 and d<=5 over F5. At the 81-vertex p=3 rung, (3,1) has 64800 prime boards, while (2,2) has 63936, with exactly 65536 total for both. The same phenomenon appears at 625 with p=5. This particular contrast holds even with the same number of blocks, unlike the elementary versus Heisenberg contrast.

## Theorem: an asymptotically exact singleton-block reader

Fix odd p. Suppose largest block <=p, N nonzero, let k=#blocks and s=#singleton blocks. For d tending to infinity, uniformly over these partitions,

    (B(lambda)-P(lambda))/U(d,k)
       = 2 (p^(k-s)-1)/(p-1) + o(1),

where

    U(d,k) = 2^((p^(d-2)+(p-1)p^(k-1)+p-2)/2).

In particular the nearest integer to the normalized decomposable count eventually equals twice the number of lines in im(N) intersect ker(N). This recovers s exactly from the marked prime-board count and cycle index. Distinct singleton counts eventually have distinct marked prime-board counts even when the cyclic marks have exactly the same cycle index. This is a new named subspace readout, not an unmarked A000568 formula.

Proof. All stable lines are in ker N. A line L in im N yields quotient fixed dimension k; otherwise it is k-1. The number of first-kind lines is (p^(k-s)-1)/(p-1), since im N intersect ker N has one basis vector per nonsingleton block. Given such a line as module (not necessarily maximal), the number of boards is exactly B(line)B(quotient)=U. Stable hyperplanes all contain im N; their restricted fixed dimension is k if they also contain ker N, and k-1 otherwise (rank drops by one exactly in the first case). The number of superior hyperplanes is also (p^(k-s)-1)/(p-1) by duality on V/(ker N+im N). Each superior hyperplane contributes U.

All inferior line/hyperplane events are smaller by the factor 2^(-(p-1)(p^(k-1)-p^(k-2))/2). There are at most 2p^d such events. Any intermediate dimension a in [2,d-2] contributes at most 2^((p^a+p^(d-a)-2)/2) <= 2^((p²+p^(d-2)-2)/2) because even unrestricted Cayley boards obey this product. There are <=p^(d²+d) subspaces (enumerate all generating lists of length <=d). Distinct lines cannot both be modules; likewise distinct hyperplanes. Line/hyperplane intersections can occur only nested, and have at most 2^((p^(d-2)+2p-3)/2) boards by the three successive unconstrained sections. There are <=p^(2d) such pairs. The union bound and two-term inclusion-exclusion therefore sandwich the decomposable count between the leading sum plus negligible upper defects and the leading sum minus negligible pair overlaps. All error bounds divided by U tend uniformly to zero, since k>=d/p (largest block <=p) and exponential growth p^k overwhelms the p^O(d²) prefactors. That proves the absolute o(1) error, sufficient for nearest-integer recovery.

## Standalone finite replay

```js
function partitions(n,max=n){if(!n)return [[]];let out=[];for(let a=Math.min(n,max);a>=1;a--)for(let q of partitions(n-a,a))out.push([a,...q]);return out}
function compute(p,D){const mod=x=>((x%p)+p)%p,inv=x=>{for(let i=1;i<p;i++)if(x*i%p===1)return i;throw Error("inv")};
 function rank(rows,d){rows=rows.map(x=>x.slice());let r=0;for(let j=0;j<d&&r<rows.length;j++){let i=r;while(i<rows.length&&!rows[i][j])i++;if(i===rows.length)continue;[rows[i],rows[r]]=[rows[r],rows[i]];let z=inv(rows[r][j]);for(let k=j;k<d;k++)rows[r][k]=rows[r][k]*z%p;for(let i=r+1;i<rows.length;i++){let a=rows[i][j];if(a)for(let k=j;k<d;k++)rows[i][k]=mod(rows[i][k]-a*rows[r][k])}r++}return r}
 function jt(rs){let c=[];for(let i=0;i<rs.length-1;i++)c.push(rs[i]-rs[i+1]);let out=[];for(let i=c.length-1;i>=0;i--)for(let j=0;j<c[i]-(c[i+1]??0);j++)out.push(i+1);return out}
 function B(l){let o=1;while(o<l[0])o*=p;let orbit=0n;for(let j=0;j<o;j++){let k=j===0?o:1,t=j;while(j!==0&&t%p===0){k*=p;t/=p}let ker=l.reduce((s,x)=>s+Math.min(x,k),0);orbit+=BigInt(p)**BigInt(ker)}orbit/=BigInt(o);return 2n**((orbit-1n)/2n)}
 function subsets(d,k,a=[],s=0){if(!k)return [a];let out=[];for(let i=s;i<=d-k;i++)out.push(...subsets(d,k-1,a.concat(i),i+1));return out}
 let cache={};
 for(let d=1;d<=D;d++)for(let l of partitions(d)){let b=B(l),P=b,terms=new Map(),N=Array(d).fill(-1),off=0;
  for(let m of l){for(let j=1;j<m;j++)N[off+j]=off+j-1;off+=m}
  function apply(v){let w=Array(d).fill(0);for(let i=0;i<d;i++)if(N[i]>=0)w[N[i]]=v[i];return w}
  for(let k=1;k<d;k++)for(let piv of subsets(d,k)){let R=Array.from({length:k},()=>Array(d).fill(0));piv.forEach((j,i)=>R[i][j]=1);let free=[];for(let i=0;i<k;i++)for(let j=piv[i]+1;j<d;j++)if(!piv.includes(j))free.push([i,j]);
   function reduce(v){v=v.slice();for(let i=0;i<k;i++){let a=v[piv[i]];if(a)for(let j=piv[i];j<d;j++)v[j]=mod(v[j]-a*R[i][j])}return v}
   for(let a=0;a<p**free.length;a++){let t=a;for(let [i,j] of free){R[i][j]=t%p;t=Math.floor(t/p)}if(!R.every(row=>reduce(apply(row)).every(x=>x===0)))continue;
    let rr=[k],qq=[d-k],rows=R.map(x=>x.slice()),img=Array.from({length:d},(_,i)=>i);
    for(let j=1;j<=d;j++){rows=rows.map(apply);rr.push(rank(rows,d));img=img.map(v=>v<0?-1:N[v]);let I=[...new Set(img.filter(v=>v>=0))].map(i=>{let v=Array(d).fill(0);v[i]=1;return reduce(v)});qq.push(rank(I,d))}
    let u=jt(rr).join(","),v=jt(qq).join(","),key=u+"|"+v;terms.set(key,(terms.get(key)??0)+1);
   }
  }
  for(let [key,m] of terms){let [u,v]=key.split("|");P-=BigInt(m)*cache[u].B*cache[v].P}
  cache[l.join(",")]={B:b,P};
 }return cache
}
let data={3:compute(3,6),5:compute(5,5)};
for(let [p,a,b,_,Da,Db] of [[3,"3,1","2,2","33","736","1600"],[3,"3,1,1","2,2,1","99","19873280","69294080"],[3,"3,2,1","2,2,2","261","9323858466183040","29273396736097024"],[3,"3,1,1,1","2,2,1,1","297","590383626151986732544","2361264288631095546880"],[5,"3,1","2,2","145","34141696","216925696"],[5,"4,1","3,2","645","38516801625905604603904","226673591177775582306304"],[5,"3,1,1","2,2,1","725","41538374869411915197156589985787904","249230249210652650232328375430139904"]]){
 if(data[p][a].B-data[p][a].P!==BigInt(Da)||data[p][b].B-data[p][b].P!==BigInt(Db))throw Error("readout")
}
```

Three archive routes:
- [Pascal Smith budgets for two Jordan blocks](https://github.com/eliottcassidy2000/math/commit/2ce0386602f1410d3408b8ad61327011f32c8eeb) distinguishes block lengths that have the same total rank; here singleton blocks determine the extra marked count readout.
- [Local Coxeter Jordan blocks of a multiarm star](https://github.com/eliottcassidy2000/math/commit/b12a84fc2d29d06a776cfda8f922e79f9e2f1f64) motivates using named subspaces under a repeated local action instead of scalar cycle counts.
- [Singer modules and alternating triple chains](https://github.com/eliottcassidy2000/math/commit/d7e785523b678b1b34fffac06eee16155e6bc246) suggests distinguishing the minimal and maximal module shores; both contribute equally to the leading readout.

Next: can the next terms distinguish all remaining Jordan block lengths among partitions with the same d,k,s? The exact recursion permits testing that question without enumerating individual tournaments.
