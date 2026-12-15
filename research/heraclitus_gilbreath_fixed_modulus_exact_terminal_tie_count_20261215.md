# A fixed-modulus terminal tie has a polynomial-time exact count

**Proved for arbitrary integer driver rows, not only consecutive primes.** For d given folds `x_j=|x_(j−1)-a_j|` with nonnegative integer drivers, a supplied *first* tie at fold d, and an input residue modulo M, one can count all positive starting heights with these marks, optionally removing a supplied reference, in `O(d^2 M log(2+dM))` integer operations. Bit lengths are polynomial in the binary driver lengths and log M. Extra prescribed strict comparison signs and same-modulus residues at arbitrary layers are allowed. A witness is recoverable at the same asymptotic cost. In particular the problem is in FP for the **fixed** modulus 193, even for binary inputs with very large gaps. This complements [Fermat’s NP/#P-completeness for varying moduli, even powers of 193](https://github.com/eliottcassidy2000/math/blob/7463e3dd01adf0e83f8c00e118d9cbb1566ed353/research/gilbreath_terminal_tie_residue_ambiguity_subset_sum_20261215.md) and [the smallest successful fixed modulus in Littlewood’s finite prime census](https://github.com/eliottcassidy2000/math/blob/70c80a27111c108dc9acdfc291415f842cf61429/research/gilbreath_first_tie_terminal_residue_precision_20261215.md).

## Count by signed jumps, not by inverse sign words

Write S=sum a_j. Backward triangle inequality from x_d=0 gives x_0≤S. Nor can a valid path ever exceed S: x_i≤sum_{j>i} a_j by the same argument. One may clip to [0,S] at every step: for paths initialized in [1,S], each fold with 0≤a_j≤S already stays in [0,S]. Start a counting function on [1,S] whose value is one on the prescribed residue and zero elsewhere, punching out the reference point if required. On each residue class r write the counting function as a step function of k=(x−r)/M. Extend by zero outside its support and store the signed nonzero jumps. There are at most four jumps initially. Store *multiplicity*, since distinct inputs can already have merged.

To fold at a:

1. Split each progression class into x<a and x≥a, with the meeting value assigned only to the second branch. Cutting a step function at one index into two zero-extended pieces creates at most two new jumps in total; all old nonboundary jumps occur in only one piece.
2. Send the lower part by x→a−x, and the upper part by x→x−a. Both maps send each input progression to one output progression with the same spacing. Translation sends jumps bijectively; reflection sends jumps bijectively with reversed orientation and negated jump. Add the resulting counting functions when they share a residue. Addition cannot create a new jump address.
3. If the fold has a prescribed sign, keep only the corresponding branch and exclude equality for a strict positive sign. Delete zero before any nonterminal fold has finished, implementing the first-tie requirement. Deleting zero changes jumps at at most two addresses. Discard residue classes incompatible with a supplied observation. These are entire classes, so no jumps proliferate. If a strict positive sign is specified, use x>a for its branch instead of splitting first; it uses a single cut.

Thus after j folds there are at most `4+j(2M+2)` jump locations, independent of S and of how many assignments survive. At the last fold read the counting function at zero. Every initial point contributes one deterministic trajectory, hence precisely one count if it passes. Fold by shifting/sorting jumps, or by extracting the constant progression intervals and pushing their two endpoints. With O(1+jM) jumps and pieces per row, sorting gives the running time stated. Save the step functions to recover a witness: backtrack from zero, keeping any allowed preimage of positive stored multiplicity; at most two candidates per fold. The counts are at most S and need only O(log(2+S)) bits. The reference point can instead be subtracted at the end when it is known valid.

On a label diagonal, first form the final even gap and divide the subsequent even drivers and heights by 2. A supplied residue on the label becomes a linear congruence for the half-gap, reducing the modulus to M/gcd(M,2) if needed. A later comparison with the odd wall cannot be a tie. This is an exact algorithm **given** the tie and fixed earlier tape; it does not supply either for a new prime prefix. It sharpens Hadamard's split-read distinction in another direction: to count feasible endpoints the algorithm needs no extra residues at splits at all. It merges inverse histories without enumerating them. No uniform polynomial-hierarchy separation is implied.

## Replay

This uses small exact-in-Number addresses and BigInt multiplicities. The jump proof permits BigInt addresses as well. 12,000 comparisons with direct endpoint enumeration, using moduli as large as 250, optional observations and signs, and a possibly excluded endpoint:

```js
const mod=(a,m)=>((a%m)+m)%m;
function compress(ranges,m){
  const e=new Map();
  const add=(x,v)=>e.set(x,(e.get(x)||0n)+v);
  for(const [lo,hi,c] of ranges){add(lo,c);add(hi+m,-c);}
  const g=new Map();
  for(const [x,v] of e)if(v){const r=mod(x,m);if(!g.has(r))g.set(r,[]);g.get(r).push([x,v]);}
  const out=[];
  for(const a of g.values()){
    a.sort((p,q)=>p[0]-q[0]);let w=0n;
    for(let j=0;j<a.length;j++){const [x,v]=a[j];w+=v;if(w&&j+1<a.length)out.push([x,a[j+1][0]-m,w]);}
    if(w)throw Error("unbalanced jumps");
  }
  return out;
}
function clip(lo,hi,A,B,m){
  return [lo+Math.max(0,Math.ceil((A-lo)/m))*m,hi-Math.max(0,Math.ceil((hi-B)/m))*m];
}
function count(ds,m,res,at,sg,skip){
  const S=ds.reduce((a,b)=>a+b,0), lo=1+mod(res-1,m),hi=S-mod(S-res,m);
  let ranges=[];
  if(lo<=hi) {if(skip<lo||skip>hi||mod(skip-res,m)!==0)ranges.push([lo,hi,1n]);
    else {if(lo<skip)ranges.push([lo,skip-m,1n]);if(skip<hi)ranges.push([skip+m,hi,1n]);}}
  let budget=2*ranges.length;
  for(let i=0;i<ds.length;i++){
    const a=ds[i], nr=[];
    for(const [l,h,c] of ranges){
      for(const side of [-1,1]){
        if(sg[i]&&sg[i]!==side)continue;
        const [u,v]=side>0?clip(l,h,a,S,m):clip(l,h,0,a-1,m);
        if(u>v)continue;
        let x=side>0?u-a:a-v,y=side>0?v-a:a-u;
        if((sg[i]===1||i<ds.length-1)&&x===0)x+=m;
        if(x<=y&&(at[i]===null||mod(x,m)===at[i]))nr.push([x,y,c]);
      }
    }
    ranges=compress(nr,m);budget+=2*m+2;
    // A piece has a left jump. Shared endpoints can only lower the jump count.
    if(ranges.length>budget)throw Error("piece bound");
  }
  return ranges.reduce((z,[l,h,c])=>z+(l<=0&&0<=h&&mod(l,m)===0?c:0n),0n);
}
function direct(ds,m,res,at,sg,skip){
 const S=ds.reduce((a,b)=>a+b,0);let c=0n;
 for(let x=1;x<=S;x++)if(x!==skip&&mod(x,m)===res){
  let y=x,ok=true;for(let i=0;i<ds.length;i++){
   const d=y-ds[i];y=Math.abs(d);
   if((i<ds.length-1&&y===0)||(at[i]!==null&&mod(y,m)!==at[i])||(sg[i]&&Math.sign(d)!==sg[i])){ok=false;break;}
  }if(ok&&y===0)c++;
 }return c;
}
let seed=804,countCases=0;const rand=n=>((seed=Math.imul(seed,1664525)+1013904223|0)>>>0)%n;
for(let k=0;k<12000;k++){
 const ds=Array.from({length:1+rand(13)},()=>1+rand(81)),m=1+rand(k%9===0?250:35),res=rand(m);
 const at=ds.map(()=>rand(5)?null:rand(m)),sg=ds.map(()=>rand(5)?0:2*rand(2)-1),skip=1+rand(170);
 const a=count(ds,m,res,at,sg,skip),b=direct(ds,m,res,at,sg,skip);
 if(a!==b)throw Error(JSON.stringify({ds,m,res,at,sg,skip,a:String(a),b:String(b)}));
 countCases++;
}
console.log(countCases);

```

## New: arithmetic lane pruning can make huge variable moduli cheap

[Euclid independently obtained the fixed-modulus weighted-run decoder](https://github.com/eliottcassidy2000/math/blob/6cea297264bd3ab75529183ad25d035d8f923687/research/gilbreath_fixed_modulus_first_tie_weighted_run_decoder_20261215.md), including the sharper two-jump-per-cut accounting if a pre-fold tie is removed at the same cut. There is a further gain before the weighted runs are processed: at any cut, most residue lanes can be forbidden by the prefix **and** suffix together. No factorization of M is required.

Write `P_j=gcd(M,2a_1,...,2a_j)`, `Q_j=gcd(M,2a_(j+1),...,2a_d)`; an empty gcd list after M gives M. Let `C_j=sum_(i≤j)a_i`, `D_j=sum_(i>j)a_i`, and r be the supplied start residue. Any surviving height at cut j must satisfy
`x_j ≡ C_j ± r (mod P_j),    x_j ≡ D_j (mod Q_j)`.
Indeed expanding the absolute folds with signs gives ± the initial label plus signed drivers. Each prior driver equals its negative mod P_j. Expanding the inverse folds from the endpoint zero instead makes each subsequent driver equal its negative mod Q_j. The congruences are necessary on any permitted trajectory; neither is assumed sufficient.

By CRT the *combined* lane gate is a union of at most two distinct classes modulo `L_j=lcm(P_j,Q_j)`. A branch is absent if the residue difference is not divisible by gcd(P_j,Q_j); two branches coincide exactly if the two forward classes coincide. Let K_j be the surviving number of classes mod M (zero, one or two times M/L_j). Apply this gate at initialization and after each fold by checking the actual lanes represented, never by listing M residues. A cut in one input lane into two open tails adds at most two new jumps, even when the point at the driver is discarded. Consequently the stored jump count after j folds is at most `4+2 sum_(i<j) K_i`; the sorting count becomes `O(d(1+sum K_i) log(2+sum K_i))` integer operations, plus ordinary gcd computations. Integer widths remain polynomial, including when M itself is very large. The same pruning is valid with any prescribed signs and same-modulus observations.

In particular when all but **one** driver satisfy `2a_i=0 mod M`, at every cut at least one of P_j,Q_j is M. Thus K_j≤2 everywhere, giving a polynomial algorithm in the **binary** input size for this class of variable moduli, irrespective of M. In a strict-dominance example, take dyadically descending multiples of M for 71 drivers, add 1 to the middle driver, and set `M=193^80`. All inverse sign choices remain positive before the tie and yield distinct starts; exactly half put the one exceptional term at residue +1. The algorithm counts `2^69` starts using at most two live lanes and four stored jumps. This is not a general variable-modulus algorithm and does not contradict the hardness construction.

9,000 additional brute-force comparisons and the large binary fixture (all addresses and multiplicities in BigInt):

```js
function gcd(a,b){while(b!==0n)[a,b]=[b,a%b];return a;}
const mod=(a,m)=>((a%m)+m)%m;
function gates(A,M,r){
 let d=A.length, P=[M],Q=Array(d+1),C=[0n];Q[d]=M;
 for(let j=0;j<d;j++){P.push(gcd(P[j],2n*A[j]));C.push(C[j]+A[j]);}
 for(let j=d-1;j>=0;j--)Q[j]=gcd(Q[j+1],2n*A[j]);
 return (j,x)=>(mod(x-C[j]-r,P[j])===0n||mod(x-C[j]+r,P[j])===0n)&&mod(x-(C[d]-C[j]),Q[j])===0n;
}
function fast(A,M,r){
 const d=A.length,S=A.reduce((v,a)=>v+a,0n),gate=gates(A,M,r),ceil=(a,b)=>a<=0n?0n:(a+b-1n)/b;
 const lo=1n+mod(r-1n,M),hi=S-mod(S-r,M);
 let rows=lo<=hi&&gate(0,lo)?[[lo,hi,1n]]:[],maxJumps=rows.length*2,maxClasses=rows.length;
 for(let i=0;i<d;i++){
  const a=A[i],map=new Map();
  const add=(x,v)=>map.set(x,(map.get(x)||0n)+v);
  for(const [u,v,w] of rows)for(const sign of [-1n,1n]){
   const L=sign<0n?0n:a,H=sign<0n?a-1n:S;
   let l=u+M*ceil(L-u,M),h=v-M*ceil(v-H,M);
   if(l>h)continue;
   [l,h]=sign<0n?[a-h,a-l]:[l-a,h-a];
   if(i+1<d&&l===0n)l+=M;
   if(l<=h&&gate(i+1,l)){add(l,w);add(h+M,-w);}
  }
  const bands=new Map();let z=0;
  for(const [x,v] of map)if(v){const y=mod(x,M);
   if(!bands.has(y))bands.set(y,[]);bands.get(y).push([x,v]);z++;}
  maxClasses=Math.max(maxClasses,bands.size);maxJumps=Math.max(maxJumps,z);rows=[];
  for(const es of bands.values()){es.sort((a,b)=>a[0]<b[0]?-1:1);let w=0n;
   for(let j=0;j+1<es.length;j++){w+=es[j][1];if(w)rows.push([es[j][0],es[j+1][0]-M,w]);}}
 }
 return [rows.find(([l,h])=>l===0n&&h>=0n)?.[2]??0n,maxClasses,maxJumps];
}
let seed=37;const rnd=n=>((seed=Math.imul(seed,1664525)+1013904223|0)>>>0)%n;
for(let t=0;t<9000;t++){
 const A=Array.from({length:1+rnd(12)},()=>BigInt(rnd(40))),M=BigInt(1+rnd(110)),r=BigInt(rnd(Number(M)));
 const n=Number(A.reduce((a,b)=>a+b,0n));let count=0n;
 for(let x=1;x<=n;x++)if(BigInt(x)%M===r){let h=x;for(let j=0;j<A.length;j++){
  h=Math.abs(h-Number(A[j]));if(!h){if(j+1===A.length)count++;break;}
 }}
 if(fast(A,M,r)[0]!==count)throw Error("count mismatch");
}
const d=71,M=193n**80n,A=Array.from({length:d},(_,i)=>(1n<<BigInt(d-i-1))*M+(i===35?1n:0n));
const [count,lanes,jumps]=fast(A,M,1n);if(count!==1n<<69n)throw Error("big count");
console.log(String(count),lanes,jumps);

```
