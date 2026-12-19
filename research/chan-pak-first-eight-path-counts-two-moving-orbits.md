# The first eight exact path counts with two moving seven-orbits

Extending [the absolute minimum](https://github.com/eliottcassidy2000/math/blob/e8f98938f371f22466be000ba56598d082a6f645/research/euler-chan-pak-two-orbits-global-minimum-without-primality.md), the first eight **distinct** Hamilton-path counts of strong tournaments admitting an order-seven automorphism with at least two moved orbits are exactly
```
3348219, 3378501, 3409371,
3982769, 4040883, 4099977,
4678569, 4698337.
```
The first seven come from uniformly joined seven-orbits with return paths of lengths one, two or three **interior vertices**. The eighth is the first nonuniform cross mask and occurs only at order fourteen. In particular the absolute minimum is unique up to isomorphism; the mixed-skew entries 3378501 and 4040883 each have two converse classes, and each of the other first seven entries has one class. This is a finite-edge spectrum for a prescribed symmetry, not Chan–Pak coverage.

## Return-run splitting excludes all longer shortcuts

If any pair of moved orbits has a nonconstant cross mask, it induces a strong fourteen-vertex core with at least [4,698,337 paths](https://github.com/eliottcassidy2000/math/blob/e8f98938f371f22466be000ba56598d082a6f645/research/euler-chan-pak-two-orbits-global-minimum-without-primality.md). A proper strong extension strictly increases the count. Otherwise every pair of moved orbits is uniformly joined. Choose A→B and a shortest return from B to A, with interior sequence W=(w_1,…,w_s), s≥1. Since fixed outsiders also attach uniformly to each moved orbit, minimality forces B→w_1, w_j→B for j>1, w_s→A, and A→w_j for j<s. Inside W the consecutive arcs point forward and every nonconsecutive arc points backward. Thus the induced board is exactly a named return template T_s with two seven-orbits.

For s≥2 any cut of W into two nonempty consecutive runs lets us expand every Hamilton path of T_2: replace its two singleton labels X,Y by the two runs. The required predecessor and successor arcs at each run are precisely the forced endpoint arrows just listed. If X,Y occur consecutively, their expansion is the same for every cut and this bank is in bijection with the paths of T_1. Otherwise the split is recovered from where A or B interrupts W, so different cuts give disjoint paths. Therefore
```
H(T_s) ≥ H(T_1) + (s−1)(H(T_2)−H(T_1)).
```
For the minimum skew choices (both interval), H(T_1)=3348219, H(T_2)=3982769. For any different skew choices the same counting interpretation is coefficientwise monotone: only the single-run weight increases, while all other run weights are unchanged. Already at s=4 the displayed lower bound gives 5251869, above the eighth target. Hence only s=1,2,3 matter.

## Actual counts and proper enlargements

For consecutive returns s=1,2,3 the exact counts by orbit types II, IP, PI, PP (I=interval and P=Paley) are
```
s=1: 3348219  3378501  3378501  3409371
s=2: 3982769  4040883  4040883  4099977
s=3: 4678569  4769415  4769415  4862025
```
For a proper enlargement of one of these templates, either a mixed outsider gives a strong extension by one, or two uniform outsiders must complete a return triangle around the template. In the second case there are at least twice as many paths (put the ordered outsider pair before or after each template path), already above the cutoff. In the mixed case the outsiders attach uniformly to each seven-orbit. Test their two orbit incidences and their s singleton incidences by the quotient DP; the minimum (over the interval choices, which minimize path counts) is 6952463, 7934913, 8978613 at s=1,2,3 respectively. All exceed the cutoff. This proves there is no hidden larger uniform witness between the first eight values.

The quotient DP uses the [exact block-run weights](https://github.com/eliottcassidy2000/math/blob/74e7574a196e066898e3178cda69bece11eb5af1/research/chan-pak-sevenfold-nonrigid-frontier-five-primes.md) for each moving orbit. Keep their run counts, the subset of visited singleton labels, and the last quotient label. Consecutive runs cannot use the same label. At completion multiply by the two run weights. This also applies when a singleton label is a representative of an extra orbit, because only the induced graph is counted and all other vertices may be inserted afterwards.

For the isomorphism claim in the first seven, the full outdegrees identify the roles: for s=1 they are 10,4,7; for s=2 they are 11,4,1,14; for s=3 they are 12,4,1,8,15, listed as A,B then the return path. Thus two witnesses with different skew types on a fixed role cannot be isomorphic. Reversing the tournament swaps A and B and reverses the return. Each internal cyclic type is self-converse by negation, giving the asserted pairs.

Exact small-state replay:
```js
const out=(function(){
function bound(q,type=[0,0]){
 const W=[[0,175,1638,6678,15120,20160,15120,5040],[0,189,1638,6678,15120,20160,15120,5040]],n=q.length,sm=(1<<(n-2))-1,dp=new Float64Array(64*(sm+1)*n),v=(a,b,m,i)=>(((a*8+b)*(sm+1)+m)*n+i);
 for(let i=0;i<n;i++)dp[v(i===0?1:0,i===1?1:0,i>=2?1<<(i-2):0,i)]=1;
 let H=0;
 for(let a=0;a<=7;a++)for(let b=0;b<=7;b++)for(let m=0;m<=sm;m++)for(let i=0;i<n;i++){
  const z=dp[v(a,b,m,i)];if(!z)continue;if(a>0&&b>0&&m===sm)H+=z*W[type[0]][a]*W[type[1]][b];
  for(let j=0;j<n;j++)if(q[i]>>j&1){
   if(j===0&&a<7)dp[v(a+1,b,m,j)]+=z;
   if(j===1&&b<7)dp[v(a,b+1,m,j)]+=z;
   if(j>=2&&!(m>>(j-2)&1))dp[v(a,b,m|1<<(j-2),j)]+=z;
  }
 }
 return H;
}
const strong=q=>q.every((_,i)=>{let S=1<<i;for(let k=0;k<q.length;k++)for(let j=0;j<q.length;j++)if(S>>j&1)S|=q[j];return S===(1<<q.length)-1;});


const a=[[2,4,1],[6,4,8,3],[14,4,8,18,7]];
function ext(q){
 let v=Infinity;
 for(let mask=0;mask<1<<q.length;mask++){
  const u=[...q,0];for(let j=0;j<q.length;j++)if(mask>>j&1)u[j]|=1<<q.length;else u[q.length]|=1<<j;
  if(strong(u))v=Math.min(v,bound(u));
 }
 return v;
}
const out={values:a.map(q=>[[0,0],[0,1],[1,0],[1,1]].map(t=>bound(q,t))),mixed:a.map(ext)};
return out;
})();
if(JSON.stringify(out)!=='{"values":[[3348219,3378501,3378501,3409371],[3982769,4040883,4040883,4099977],[4678569,4769415,4769415,4862025]],"mixed":[6952463,7934913,8978613]}')throw Error("uniform return");
```
