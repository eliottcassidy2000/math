# Four independent Gilbreath swaps first fit at depth ten, span 342

**Scope.** Four disjoint swaps of adjacent gaps from a common two-valued positive even palette. Their four bits must all change the apex, and all sixteen words must pass the ordinary prime-wheel admissibility test (not assumed prime). Extends the [actual three-pair bank](https://github.com/eliottcassidy2000/math/blob/2bd7c7f8d343a2f1d6addd5a1e388104e60bc966/research/cauchy-gilbreath-actual-prime-three-pair-marginal-bank.md) and [seven-pair wheel bound](https://github.com/eliottcassidy2000/math/blob/ae611ec8cabd3b4cb504d83174c8e4f00fe2e143/research/hadamard-gilbreath-undilated-switch-bank-dickson.md).

Let A<B. After the first fold every cell lies in {0,B-A}; thus the apex is (B-A) times the parity of the B-sites among the nonzero Pascal row positions. A swap changes that parity exactly when it crosses a 0/1 boundary in the Lucas row. Four independent switches require a matching of size four in the path of those boundaries. For depths 0 through 9 the matching sizes are 0,0,1,0,2,2,3,0,2,2. At depth 10 the support is {0,2,8,10}, the matching is unique with left endpoints {0,2,7,9}, and the three fixed positions are 4,5,6. Depth 11 has only two boundary edges. At depth 12 the support is {0,4,8,12}; the four possible matchings have left endpoints (0,3 or 4,7 or 8,11). This gives the smallest depth, not a statement about nonadjacent exchanges or larger palettes.

## Exact arithmetic results

For depth 10 the minimum possible span is 342, with both individual phases and one common wheel phase. The only minimizers have A=18, B=42 and fixed triples (42,42,18), (42,18,42), (18,42,42). The least possible larger gap is likewise 42, attained only by these three charts. At depth 12 the analogous minimum span is 750, uniquely (30,90), left endpoints (0,3,8,11), fixed word (90,30,30,30,90). Both minima are in ordinary gap units, not half-gap units.

For the first depth-ten chart, the union of all sixteen prime-site offset sets is

    0,18,42,60,78,102,120,162,204,222,240,264,282,300,324,342.

Allowed common starting residues modulo 2,3,5,7,11,13 are respectively {1},{1,2},{4},{4},{7},{3,6,11}. Exactly six residues modulo 30030 survive: 7949,12569,17189,17959,22579,27199. For the other two fixed triples replace the mod-11 choice by 5 or 3. Every larger prime has more residues than the sixteen union sites. The 16 masks split into two eight-window banks; every three-coordinate marginal agrees and the integer apices differ by 24. The pair boundaries and three fixed cells are preserved.

## Exact finite minimization

At depth d the span is 4(A+B) plus d-7 fixed gaps. Thus for a candidate span C any admissible B must satisfy 4B<C. The following code exhausts all even A<B under that bound and all fixed bits and possible matchings. For a single word with d+2 designated sites every prime larger than d+2 is automatically safe. For the common phase, the union has d+6 sites. The finite table counts every candidate under its span cap, not just candidates that passed a preliminary sieve.

```js
function board(d,P,A,B,f,m){
 let g=Array(d+1).fill(null);
 P.forEach((k,j)=>{let b=(m>>j)&1;g[k]=b?B:A;g[k+1]=b?A:B});
 let r=0;for(let k=0;k<=d;k++)if(g[k]===null)g[k]=(f>>r++&1)?B:A;
 let v=[0];for(let x of g)v.push(v.at(-1)+x);return v;
}
for(let [d,Ps,C] of [[10,[[0,2,7,9]],342],[12,[[0,3,7,11],[0,3,8,11],[0,4,7,11],[0,4,8,11]],750]]){
 let candidates=0,individual=[],common=[];
 for(let B=4;4*B<C;B+=2)for(let A=2;A<B;A+=2)
 for(let P of Ps)for(let f=0;f<1<<(d-7);f++){
  let H=Array.from({length:16},(_,m)=>board(d,P,A,B,f,m)),span=H[0].at(-1);
  if(span>C)continue;candidates++;
  const ok=[2,3,5,7,11,13,17].every(p=>H.every(v=>new Set(v.map(x=>x%p)).size<p));
  if(!ok)continue;
  individual.push([A,B,P,f,span]);
  if([2,3,5,7,11,13,17].every(p=>new Set(H.flat().map(x=>x%p)).size<p))
    common.push([A,B,P,f,span]);
 }
 console.log({d,candidates,individual,common});
}
```

Counts: depth10 1,809 candidates, exactly the three minimizers above pass; depth12 104,652 candidates, exactly the stated minimizer passes. Separately enumerate B<=42 and f<8 with no span restriction: the only surviving depth-ten charts are the same three. This proves sharpness without assuming a search cutoff on the optimal larger gap.

## Actual prime census

A segmented Eratosthenes sieve through 1,000,000,000 visited exactly 50,847,534 primes. Keeping the last 13 gaps, it found **no** two-valued depth-10 or depth-12 window whose first two gaps are distinct (a necessary condition of any of these matchings). Therefore not even one word of a four-switch bank at either depth occurs in this finite prefix, regardless of palette. The first two possible short windows were also checked directly from 2,3,5,7,11,13,17,19,23,29,31,37,41. For portable exact replay:

```js
const N=1e9,B=4e6,small=new Uint8Array(Math.floor(Math.sqrt(N))+1),pr=[];
for(let p=2;p<small.length;p++)if(!small[p]){pr.push(p);for(let j=p*p;j<small.length;j+=p)small[j]=1}
let R=new Int32Array(16),i=0,last=2,pi=1,counts=[0,0];
for(let lo=3;lo<N;lo+=2*B){
 let len=Math.min(B,Math.floor((N-lo+1)/2)),s=new Uint8Array(len);
 for(let p of pr)if(p!==2){let k=Math.max(p*p,Math.ceil(lo/p)*p);if(!(k&1))k+=p;for(let j=(k-lo)/2;j<len;j+=p)s[j]=1}
 for(let j=0;j<len;j++)if(!s[j]){
  let p=lo+2*j;R[i++&15]=p-last;last=p;pi++;
  for(let d of [10,12])if(i>=d+1){
   let st=i-d-1,a=R[st&15],b=R[(st+1)&15];if(a===b)continue;
   let ok=true;for(let k=2;k<=d;k++){let x=R[(st+k)&15];if(x!==a&&x!==b){ok=false;break}}
   if(ok)counts[(d-10)/2]++;
  }
 }
}
console.log({pi,counts}); // 50847534, [0,0]
```

This is evidence that the neighboring three-pair actual construction does not trivially scale to four. It is not an impossibility theorem for all actual primes. The 342 wheel is a concrete target for the shared-guard Dickson construction. The right next test broadens the gap palette while preserving a common integer contrast: allow two adjacent switch blocks to have different baselines connected by fixed ramps with first-fold values 0 or the shared contrast. A purely parity check misses this explicit integer bound. 
