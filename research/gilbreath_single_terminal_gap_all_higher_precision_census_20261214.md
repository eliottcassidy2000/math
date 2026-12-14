# One changed terminal gap: the mod-4 alias does not lift to any higher chart in the first 16,384 depths

Keep the complete genuine prime prefix through the penultimate prime. Replace **only** the last gap by a larger positive integer x. At every depth n=1,...,16384 (last original prime 180533), and **simultaneously for every binary chart modulus H>=8**, the following was verified: if x agrees with the original gap g modulo 2H and the whole chart agrees modulo H, the wall apex also agrees modulo 2H. Allowing every integer x, rather than only prime endpoints, gives a stronger finite negative result. Unlike [the mod-4 example](https://github.com/eliottcassidy2000/math/blob/3741c177d87eba6a088d2a25aa646c2e428824b7/research/gilbreath_last_prime_minimal_displacement_contraction_20261214.md), none of these tests misses the higher bit. This is not an all-depth statement, a claim about several changed gaps, or a bound on true Gilbreath heights.

## One small finite head plus two certified rays

At depth n let A_t be the fixed neighbor of the altered rightmost entry at row t, and let B_0=g, B_(t+1)=|B_t−A_t| be the original affected diagonal. All other cells are unchanged. Any matching replacement x starts in g mod 16. At the first comparison with B_t<A_t and B_(t+1) not divisible by 4, equality mod 8 forces the negative sign in the replacement. Its current height z_t is at least x−Σ_(j<t) A_j, so x<Σ_(j<=t) A_j. This is a rigorous cutoff on the **initial** launch. If no such comparison occurs, partition at x=Σ_(t<n) A_t. Above this sum every comparison is nonnegative and the apex is x−Σ A_t.

Only depths 1 and 3 had a ray, and in both B_n=g−Σ A_t. Thus on either ray, matching the initial label modulo 2H immediately matches the apex at that modulus, for any H. In the finite heads:

    candidates larger than g in its class mod 16            12,346
    candidates preserving every positioned cell mod 8        6,592
    of those, changes to the exact apex                           0

The cutoff minus g never exceeds 257. So the result is stronger than each individual modulus test: on the finite heads, the mod-8 chart and input mod 16 already force the **integer** apex, even if the replacement itself is not required to be prime. On the two rays only the affine difference law is claimed. In general, if a chart-mod-8 match changes the exact apex by nonzero e, there is only one binary precision at which it can flip the next bit while preserving the lower chart, namely H=2^v2(e). Check divisibility of all changed cells by H and the launch displacement by 2H. This avoids repeatedly testing different moduli.

Implementation keeps two exact diagonals: when appending the next true gap, the old right edge supplies the drivers. This uses linear working space and quadratic time to form the true rows. The candidate count is not based on any imposed size threshold or on a bounded primality list for replacements. Archive moves: [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/residue-tree-precision) distinguishes a mark invisible at 4 from a sign already forced at 8; [same-address descent](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/same-address-descent) retains the sum of the actual fold offsets on a single path; [fixed-short fibers](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger) suggests bounding a lift's head before pricing its unbounded branch.

## Exact replay (JavaScript)
```js
const scan = (N)=>{
 const cap=1300000,composite=new Uint8Array(cap+1),p=[];
 for(let v=2;v<=cap&&p.length<N+2;v++)if(!composite[v]){
  p.push(v);if(v*v<=cap)for(let w=v*v;w<=cap;w+=v)composite[w]=1;
 }
 if(p.length!==N+2)throw Error("prime sieve");
 let A=new Int32Array(N+2),B=new Int32Array(N+2);
 A[0]=1;
 const out={N,lastPrime:p.at(-1),rays:[],finiteInputs:0,matching8:0,changedApex:0,aliases:[],maxDisplacementCap:0};
 for(let n=1;n<=N;n++){
  const g=p[n+1]-p[n];B[0]=g;
  let sum=0,cut=-1;
  for(let t=0;t<n;t++){
   B[t+1]=Math.abs(B[t]-A[t]);
   sum+=A[t];
   if(cut<0&&B[t]<A[t]&&B[t+1]%4)cut=sum-1;
  }
  if(cut<0){
   out.rays.push([n,g,sum,B[n]]);
   if(g-sum!==B[n])throw Error("analyze nonzero affine offset");
   cut=sum-1;
  }
  out.maxDisplacementCap=Math.max(out.maxDisplacementCap,cut-g);
  for(let x=g+16;x<=cut;x+=16){
    out.finiteInputs++;let y=x,mask=0,t=0;
    for(;t<n;t++){
     y=Math.abs(y-A[t]);mask|=Math.abs(y-B[t+1]);if(mask&7)break;
    }
    if(t!==n)continue;
    out.matching8++;
    const e=Math.abs(y-B[n]);if(!e)continue;
    out.changedApex++;
    const H=e&-e;
    if(!(mask%H)&&!((x-g)%(2*H)))out.aliases.push([n,x,H,y]);
  }
  [A,B]=[B,A];
 }
 return out;
};
const result=scan(16384);
if (JSON.stringify(result)!==JSON.stringify({"N":16384,"lastPrime":180533,"rays":[[1,2,1,1],[3,4,3,1]],"finiteInputs":12346,"matching8":6592,"changedApex":0,"aliases":[],"maxDisplacementCap":257}))
  throw Error("census");
```
