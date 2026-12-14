# Retain every marked seed without listing the chambers

The [multiplicity ledger](https://github.com/eliottcassidy2000/math/blob/320a8a3995df3373865f0ceb55adc78a8a6f0dd/research/gilbreath_multiplicity_of_residue_interval_folds_20261214.md) evaluates provenance at T=1. That suffices to count but not to tell which marked seed arrived. We can retain the formal seed labels with the same linear number of intervals, using an arithmetic circuit rather than expanding the polynomials. The [Gray-driver subset sums](https://github.com/eliottcassidy2000/math/blob/cb4ad9b1be2b8c8fa83459dcecf6b8002566489d/research/ramanujan_gilbreath_minimum_driver_all_traces_and_apex_subset_sums.md) are a special structured instance in which a fully expanded bank may carry exponentially many words.

Fix a common integer driver, an initial interval and a named residue transcript modulo M. At height y, let P_y(T) be the sum of T^x over the original seeds x arriving at y and passing every read. There is a partition into at most 2d+3 constant-label runs on the output residue grid at depth d (including exterior zero runs). On each run store a *pair* A,B of Laurent polynomials independent of y satisfying

    P_y(T) = T^y A(T) + T^(-y) B(T).

In fact the pair records the two net orientations of the inverse path, assigning the tie to the plus branch. Initially the pair on the selected interval is (1,0) since P_y=T^y. At a fold with driver b, substitution v=b+y gives pair (T^b A,T^(-b) B). The other substitution v=b-y gives (T^(-b) B,T^b A). Suppress a branch if it fails the named residue or input range, add the pairs when both survive, and at y=0 retain only the plus substitution. This holds with no signs or subtractions in the actual seed polynomial. Support is unit-weight because a seed has a unique forward history.

The old labelled breakpoints transport through one side each, exactly as for the unweighted ledger: on adjacent **positive** output sites the two preimage edges belong to disjoint halves, and no old edge is reused by another positive output step. At most one new entrance breakpoint, and at most one extra next to a zero tie, can be created. Choosing the partition using mapped breakpoints rather than testing polynomial equality gives at most 2+2d breakpoints and no expansion. Use an immutable DAG whose operations are addition and translation of Laurent degree: there are O(d²) total nodes and exact operations to compile the full transcript. This is independent of the numerical width of the seed interval. Printing all monomials need not be fast.

The same circuit specializes to:
- exact target-height multiplicity, at T=1;
- rank-weighted sums and moments by the substitution T=exp(s) truncated in s;
- a second modular seed address, in the finite group ring T^q=1, without multiplying the simulation intervals by q;
- the minimum or maximum original seed at any prescribed apex, using min-plus or max-plus on the same nonnegative-support circuit (a shift adds its exponent and sums take the extremum).

Thus one can attach the same marked original seed to several observations and only expand the desired projection. With two independently varied ends, evaluate both labelled circuits before the mixed comparison; prime compatibility of any pair remains an external constraint. The integer shared-driver theorem is not a recognition theorem for consecutive-prime packets, nor a solution of Gilbreath or an absolute shtuka.

The replay checks the Laurent rule against explicit seed sets and counts the orientation-labelled breakpoints in 30,000 deterministic test tapes.

```js
function compose(B,a,M,H){
 let rows=new Map(Array.from({length:H+1},(_,j)=>[a+j*M,new Set([a+j*M])]));
 let decorated=new Map(Array.from(rows.keys(),y=>[y,[[1,0]]]));
 const R=[a%M];
 for(let t=0;t<B.length;t++){
  let b=B[t][0],rout=B[t][1],next=new Map(),dict=new Map();
  for(const [v,S] of rows){const w=Math.abs(v-b);if(w%M!=rout)continue;
   if(!next.has(w)){next.set(w,new Set());dict.set(w,[]);}
   for(const s of S)next.get(w).add(s);
   // v=b+epsilon*w, with one branch at the tie.
   const e=v>=b?1:-1;for(const [s,k] of decorated.get(v))dict.get(w).push([s*e,k+s*b]);
  }
  for(const [w,L] of dict){
   let got=L.map(([s,k])=>s*w+k).sort((u,v)=>u-v),want=[...next.get(w)].sort((u,v)=>u-v);
   if(got.join()!=want.join())throw Error('wrong seed polynomial');
   L.sort(([s,k],[u,v])=>s-u||k-v);
  }
  let breaks=0,old='',last=-M+rout;
  for(const w of [...dict.keys()].sort((x,y)=>x-y)){
   if(w!==last+M&&old){breaks++;old=''}
   const S=JSON.stringify(dict.get(w));if(S!==old){breaks++;old=S}last=w;
  }
  if(old)breaks++;
  if(breaks>2+2*(t+1))throw Error('partition grew too fast');
  rows=next;decorated=dict;R.push(rout);
 }
}
let seed=7;function rand(n){seed=(1664525*seed+1013904223)>>>0;return seed%n}
for(let k=0;k<30000;k++){
 let M=2+rand(17),a=1+rand(17),H=rand(35),x=a+rand(H+1)*M;
 const B=Array.from({length:1+rand(18)},()=>{const b=rand(140);x=Math.abs(x-b);return [b,x%M]});
 compose(B,a,M,H);
}
console.log('30,000 deterministic test tapes');
```
