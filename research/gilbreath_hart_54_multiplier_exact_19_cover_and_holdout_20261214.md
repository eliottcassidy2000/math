# Nineteen Hart probes suffice on the calibration census, but not on new prime launches

**Exact scoped optimum.** From multipliers 480j with 1≤j≤54, exactly **19** distinct probes are necessary and sufficient to clear every one of the 1,177 one-short hot marks invisible to the ten-rank window in the published calibration through 200,000. The same fixed bank clears only **10,154 of 13,165** similarly selected marks on new launches through two million. The gap between calibration and holdout rules out using complete coverage of the first census as evidence of all-scale coverage.

## Probe and marked census

As in [Hart's factoring variant](https://wrap.warwick.ac.uk/id/eprint/54707/) and [Lagrange's 54-probe result](https://github.com/eliottcassidy2000/math/blob/d6c46ddbe1049fe416b712ebbf4f0282e52ada6c/research/gilbreath_actual_hot_hart_multiplier_square_bank_20261214.md), one probe sets A=ceil(sqrt(480jn)), tests whether A²−480jn=B², and accepts only a proper gcd of n with A−B or A+B. A miss has no primality implication.

Use the same marks as the finite ten-rank census: retain launches whose genuine next prime is already paid at the hypothetical one-short reserve. Take earlier hot composite labels n=P+2a, and require that both n±2ℓ lie strictly outside [p_(i−10),p_(i+10)+2(g−1)], where ℓ is the least prime factor and g is the actual next half-gap. This compares with the published **full-trial-padding** convention, not a fixed additive padding or only a sparse menu. The generation of the test population uses an exact sieve (including ℓ to define geometrical blindness); each Hart probe itself uses only n. The right edge is replayed by [the exact Lucas-tail algorithm](https://github.com/eliottcassidy2000/math/blob/de5bf637a2915844032184574e163e302fba4820/research/gilbreath_sparse_lucas_binary_tail_actual_hot_census_100million_20261214.md), retaining all nonbinary integer entries.

## Exact lower certificate and holdout

Make each marked label a clause listing the Hart indices that certify it. A clause containing another clause may be dropped. The 1,177 clauses reduce to 92 minimal clauses, including three forced singleton choices. After applying those choices, discard a column if another column covers every remaining clause it covers. A pairwise disjoint collection of pending clauses is a lower bound on the remaining choices. At each recursion split on a shortest remaining clause; one of its choices must occur in every solution. Cache the largest already excluded budget for a remaining set. This exhausts the 18-probe budget and provides a 19-probe witness:
`1, 2, 3, 4, 7, 15, 17, 20, 21, 22, 30, 39, 40, 41, 42, 44, 46, 47, 54`.
This is a finite cover extraction, in the spirit of the [September Collatz decoder residual chart](https://github.com/eliottcassidy2000/math/blob/98cd373e82ea4772d623b3fb30352012e4adfd44/05-knowledge/results/collatz_procgen_20260925_incoming_synthesis.md); the probe semantics and trial labels are different.

| Fixed probe menu | Through 200,000 (1,177 marks) | New launches through 2,000,000 (13,165 marks) |
|:---|---:|---:|
| Optimized 19 from first 54 | 1,177 | 10,154 |
| First 19 | 1,088 | 8,854 |
| First 54 | 1,177 | 12,775 |
| First 128 | 1,177 | 13,165 |

At 265037, the hot marked composite 265049 is one of the holdout misses of the optimized menu; index 5, which is not in it, returns a certificate. The optimum is only for the 54 named probes and the calibration data. It does not exclude better probes outside the menu, does not claim the shortest 2-million bank, and does not resolve the live suffix or primality step. [Weil's multiplier-strip obstruction](https://github.com/eliottcassidy2000/math/blob/515b09487b2b2f370528f83673457edef2dfe068/research/weil_gilbreath_multiplier_square_strip_count_20261214.md) treats fixed-depth hot packets at much larger scales, not this actual calibrated cutoff.

~~~js
function census(N){
 const limit=N+25000,sp=new Int32Array(limit+1),ps=[];
 for(let n=2;n<=limit;n++)if(!sp[n]){
  ps.push(n);for(let v=n*n;v<=limit;v+=n)if(!sp[v])sp[v]=n;
 }
 const G=ps.map((p,i)=>i<2?0:(p-ps[i-1])/2),out=[];
 let d=[],cut=0;
 for(let i=2;ps[i]<=N;i++){
  const t=[G[i]],k=i-1,g=G[i+1],P=ps[i];
  let q=G[i]>1?1:0;
  for(let j=1;j<k&&(j<=cut||t[j-1]>1);j++){
   let old=0;
   if(j<=cut)old=d[j-1];
   else{let a=j-1;for(let s=a;;s=(s-1)&a){old^=G[i-1-s]&1;if(!s)break;}}
   t.push(Math.abs(t[j-1]-old));if(t[j]>1)q=j+1;
  }
  cut=q;d=t.slice(0,q);
  let R=0;for(let x of d)R=Math.max(x,R-x);
  const F=a=>d.reduce((v,h)=>Math.abs(v-h),a);
  if(i<10||R===0||F(g)>=R)continue;
  for(let a=1;a<g;a++)if(F(a)>=R){
   const n=P+2*a,ell=sp[n];
   if(!ell)throw Error("not composite");
   if(ps[i-10]>n-2*ell&&ps[i+10]+2*(g-1)<n+2*ell)out.push({p:P,n});
  }
 }
 return out;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function hart(n,k){
 const m=k*n,a=Math.ceil(Math.sqrt(m)),d=a*a-m,b=Math.floor(Math.sqrt(d));
 if(b*b!==d)return false;
 const g=gcd(n,a-b),h=gcd(n,a+b);return (g>1&&g<n)||(h>1&&h<n);
}

function solve(C,M,UB){
 const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
 let forced=0n;for(let c of C)if(pc(c)===1)forced|=c;
 C=C.filter(c=>!(c&forced));
 let W=Array(M).fill(0n);
 for(let i=0;i<C.length;i++)for(let v=0;v<M;v++)if(C[i]&(1n<<BigInt(v)))W[v]|=1n<<BigInt(i);
 let X=Array.from({length:M},(_,i)=>i).filter(i=>W[i]);
 X=X.filter(i=>!X.some(j=>i!==j&&(W[i]&W[j])===W[i]&&(W[i]!==W[j]||j<i)));
 const A=C.map(c=>X.filter(i=>c&(1n<<BigInt(i)))); if(A.some(a=>!a.length))throw Error("domination");
 let n=0,z=null,counts=[],memo=new Map();
 function go(un,b){
  n++;if(!un)return 0n;
  if(memo.get(un)>=b)return null;
  let U=un,union=0n,pack=0,j=-1,MN=100000;
  while(U){
   const t=U&-U;U^=t;
   const i=t.toString(2).length-1;
   const x=C[i];
   if(!(union&x)){union|=x;pack++;}
   if(A[i].length<MN){MN=A[i].length;j=i}
  }
  if(pack<=b&&b>0){
   const cand=A[j].map(i=>[i,un&~W[i]]).sort((x,y)=>pc(x[1])-pc(y[1]));
   for(const [i,v] of cand){const z=go(v,b-1);if(z!==null)return z|1n<<BigInt(i);}
  }
  memo.set(un,Math.max(b,memo.get(un)??-1));return null;
 }
 for(let b=1;b<=UB-pc(forced)&&z===null;b++){let start=n;z=go((1n<<BigInt(C.length))-1n,b);counts.push([b+pc(forced),n-start]);}
 if(z===null)throw Error("no solution within bound");
 z|=forced;
 return {ans:Array.from({length:M},(_,i)=>i+1).filter(i=>z&(1n<<BigInt(i-1))),counts,forced:pc(forced),constraints:C.length};
}
const all=census(2000000),train=all.filter(x=>x.p<=200000),test=all.filter(x=>x.p>200000);
const M=54,bits=train.map(({n})=>{let v=0n;for(let j=1;j<=M;j++)if(hart(n,480*j))v|=1n<<BigInt(j-1);return v;});
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
if(bits.some(x=>x===0n))throw Error("empty owner");
const clauses=[];for(let x of [...new Set(bits)].sort((a,b)=>pop(a)-pop(b)))if(!clauses.some(y=>(x&y)===y))clauses.push(x);
const proof=solve(clauses,M,19);
const S=[1,2,3,4,7,15,17,20,21,22,30,39,40,41,42,44,46,47,54];
if(proof.ans.join()!==S.join()||clauses.length!==92||proof.counts.some((x,i)=>x[1]!==[1,1,1,1,1,1,1,1,1,1,1,1,27,333,1439,2876][i]))throw Error(JSON.stringify(proof));
const lists=[S,Array.from({length:19},(_,j)=>j+1),Array.from({length:54},(_,j)=>j+1),Array.from({length:128},(_,j)=>j+1)];
const tally=(T,L)=>T.filter(x=>L.some(j=>hart(x.n,480*j))).length;
const C=lists.map(L=>[tally(train,L),tally(test,L)]);
if(train.length!==1177||test.length!==13165||JSON.stringify(C)!=="[[1177,10154],[1088,8854],[1177,12775],[1177,13165]]")throw Error(JSON.stringify({train:train.length,test:test.length,C}));

~~~
