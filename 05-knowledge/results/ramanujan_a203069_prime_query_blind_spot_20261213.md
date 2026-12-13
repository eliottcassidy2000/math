# Exactly what A203069 remembers about its prime tests

In [A203069](https://oeis.org/A203069), a(1)=1, and a(n) is the least unused positive integer of opposite parity to a(n−1) for which the sum is composite. The permutation determines the *whole query transcript*, but does not determine every bit of a general odd-sum feed: at an isolated gap-six pair the second blocker is not even queried. For actual primes the first unqueried odd prime is 53. The hidden-prime count has an unconditional pair-and-triple expansion.

## Exact inverse, and its limit

Replay the used-number set using the given output. At step n, every unused opposite-parity candidate below a(n) gave a prime sum, and the accepted candidate gave a composite sum. This recovers the tested sums and their outcomes, in order. Conversely, keeping those queried outcomes fixed suffices by induction to preserve the sequence and the transcript, regardless of assignments at all unqueried sums. This converse concerns abstract feeds, not alternative assignments of actual primality.

At a synchronized step n with p=2n−1, put a blocker at p and no other blocker in the local region, except that the bit at p+6 can be arbitrary. The outputs through recovery are n+2,n+1,n,n+3. The sums tested in these four steps are p,p+2,p+2,p+4,p+4 (allowing repetitions); the next test is p+8. The order remains natural until the next independent obstruction, so an isolated flip of p+6 is invisible throughout the feed. Widely separated synchronized copies realize independent such blind coordinates. For any fixed finite wheel of odd primes, for each wheel prime only the residues 0 and −6 are forbidden for p; CRT therefore permits arbitrarily many widely separated choices. Increasing the wheel from site to site gives feeds that eventually mark no multiples of any prescribed prime, without recovering their untested bits. This gives no simultaneous-prime assertion.

The [absolute displacement certificate](https://github.com/eliottcassidy2000/math/blob/d8dd131d0782519de8222ce4be5daaf051701f2d/05-knowledge/results/a203069-sharp-window-and-isolated-prime-displacements.md) implies a(n−1)≥n−9 and every unused candidate is at least n−8. Thus no sum ≤Y can be tested after step floor((Y+17)/2). The step-35 prime-sieve replay verifies that every odd prime less than 53 has been tested but 53 has not. If R(Y) counts distinct rejected sums ≤Y, the number H(Y) of unqueried odd primes is exactly π(Y)−1−R(Y) for Y≥2. In contrast to R(Y), π(Y) is external to this transcript.

## What the invisible sums count at third order

Let U(Y) count odd integers in [3,Y] never queried. Write P_g(Y) for the number of pairs p,p+g of primes with p≤Y; T_(a,b)(Y) counts triples p,p+a,p+a+b of primes with p≤Y, regardless of intermediate primes. Up to O(Y/log⁴Y),
```
H(Y) = P_6(Y) - T_(2,4)(Y) - T_(4,2)(Y) - T_(6,6)(Y).
U(Y) = π(Y) - P_4(Y) - P_6(Y) + T_(4,2)(Y) + T_(6,4)(Y) + T_(6,6)(Y).
```

Cluster actual odd primes by linking successive gaps of at most 128. Between clusters the width-eight reset from the cited certificate ensures that the greedy walk synchronizes before it can see the next cluster, so the local tests count all affected sums. The finite table below computes (H,U) for each cluster of at most three blockers, by starting at a synchronized frontier, tracking tested sums and checking that the trajectory returns to a synchronized frontier before the next possible cluster. A singleton contributes (0,1). A pair contributes (0,2) except gap four gives (0,1), and gap six gives (1,1). For each triple subtract the contributions of its three pairs and restore three copies of the singleton. Among the six nonzero rows, gaps (2,2) and (2,8) exhaust residues mod 3, so each occurs for at most finitely many actual prime triples. The other four rows give the displayed correction.

An actual cluster of at least four has each prime covered by some consecutive quadruple of diameter at most 384. Its affected interval is O(1) per prime in the cluster, by the bounded gaps and width-eight reset, and each prime participates in only O(1) tuples of the displayed offsets. For any one quadruple pattern, [Green–Tao, estimate (1.8)](https://www.numdam.org/article/JTNB_2006__18_1_147_0.pdf#page=5) gives O(Y/log⁴Y) by Selberg's upper-bound sieve; inadmissible quadruples give only O(1). There are only finitely many patterns. This bounds the discarded terms, including tuples in larger clusters. At the two counting boundaries only O(1) test or tuple starts can change classification; a large cluster touching an endpoint can instead be included in the same quadruple error. No infinitude or asymptotic lower bound for prime tuples is needed.

This refines the earlier [second-order displacement count](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/05-knowledge/results/ramanujan_a203069_second_order_prime_gap_signature_20261213.md), which tracked displaced positions rather than reconstructing individual queries.

## Replay

```js

function profile(A) {
  const blocked = new Set(A);
  const used = new Set(), seen = new Set();
  let x = -1;
  const end = Math.floor(Math.max(0,...A)/2)+32;
  for(let i=0; i<=end; i++) {
    for(let y=i%2;; y+=2) if(!used.has(y)) {
      const s=x+y+1; seen.add(s);
      if(!blocked.has(s)) { used.add(y); x=y; break; }
    }
  }
  if(x!==end || [...used].some(y=>y>end) || Math.max(...seen)>=Math.max(0,...A)+128) throw Error("not reset");
  // Later steps test precisely 2(end+1), 2(end+2), ... .
  let U=0; for(let s=0;s<=2*end;s+=2) U+=!seen.has(s);
  return [A.filter(s=>!seen.has(s)).length,U];
}
function audit() {
 const pairs=new Map();
 for(let a=2;a<=256;a+=2) pairs.set(a,profile([0,a]));
 const deviations=[];
 for(let a=2;a<=128;a+=2) for(let b=2;b<=128;b+=2) {
   const t=profile([0,a,a+b]), P=[a,b,a+b].map(d=>pairs.get(d));
   const h=t[0]-P.reduce((s,x)=>s+x[0],0);
   const u=t[1]-P.reduce((s,x)=>s+x[1],0)+3;
   if(h||u) deviations.push([a,b,h,u,new Set([0,a%3,(a+b)%3]).size<3]);
 }
 return [profile([0]),[...pairs].filter(([g,[h,u]])=>h||u!==2),deviations];
}

// audit() gives singleton [0,1], exceptional pairs [4,[0,1]],[6,[1,1]],
// and triple corrections [gap1,gap2,H,U,admissible at 3]:
// [2,2,0,1,false], [2,4,-1,0,true], [2,8,1,-1,false],
// [4,2,-1,1,true], [6,4,0,1,true], [6,6,-1,1,true].

const r=audit();
const expected=[[0,1],[[4,[0,1]],[6,[1,1]]],[[2,2,0,1,false],[2,4,-1,0,true],[2,8,1,-1,false],[4,2,-1,1,true],[6,4,0,1,true],[6,6,-1,1,true]]];
if(JSON.stringify(r)!==JSON.stringify(expected))throw Error(JSON.stringify(r));
for(let p=3;p<=201;p+=2){
 const get=(B)=>{const used=new Set(),qs=new Set(),out=[];let prev=p%4===1?1:2;
 // Start at a natural synchronized frontier, without creating artificial earlier blockers.
 const start=(p+1)/2;prev=start-1;for(let x=1;x<start;x++)used.add(x);
 for(let n=start;n<start+40;n++)for(let y=(n%2===1?1:2);;y+=2)if(!used.has(y)){
  const k=prev+y;qs.add(k);if(!B.has(k)){out.push(y);used.add(y);prev=y;break;}
 }
 return [out,qs];};
 const [a,q]=get(new Set([p]));const [b,w]=get(new Set([p,p+6]));if(a.join()!=b.join()||q.has(p+6)||w.has(p+6))throw Error("toggle "+p);
}
const actual=()=>{
 const isPrime=x=>{if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;};
 const chosen=new Set([1]), tested=new Set(), rejected=new Set();let prev=1;
 for(let n=2;n<=35;n++) for(let y=n%2===1?1:2;;y+=2)if(!chosen.has(y)){
  const s=prev+y;tested.add(s);if(isPrime(s))rejected.add(s);else{chosen.add(y);prev=y;break;}
 }
 const hidden=[];for(let s=3;s<=53;s+=2)if(isPrime(s)&&!tested.has(s))hidden.push(s);
 if(hidden.join()!=="53"||rejected.size===0)throw Error(hidden);
 return hidden;
};
console.log({r,actual:actual()});

```
