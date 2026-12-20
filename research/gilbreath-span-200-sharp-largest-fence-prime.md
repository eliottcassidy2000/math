# The span-200 fence needs a prime at least 71

[Euler's smaller progression](https://github.com/eliottcassidy2000/math/blob/caeec81b03fe5eae27fd1fb43f1e2a06c49c20e6/research/euler-gilbreath-span-200-smaller-composite-fence.md) uses primes through 71. The **largest prime in a fence is now sharp: 71**. There is no way to cover all intervening entries using primes at most 67, regardless of how their residues are changed together. This does not assert that Euler's product is the smallest modulus, since a larger prime could permit other omissions.

In fact no residue class modulo a 67-smooth integer can eventually make all unprotected offsets composite while allowing all eleven protected entries to be prime. The protected offsets are
```
0,14,32,56,84,114,144,146,176,182,200.
```
If a modulus prime divides a protected entry on the entire progression, that entry cannot stay eligible for prime realizations; if an unprotected entry is coprime to the modulus, Dirichlet's theorem gives infinitely many prime values there. Thus any such progression must give the finite prime-row cover used below. Prime powers change neither divisibility nor the necessary coprimality condition.

## Exact finite cover certificate

For each prime p the available row with label a covers t≡a mod p and may be used only if no protected offset has that label. Choose at most one row at each prime. At 2,3,5 the unique available rows have labels 1,1,3 respectively; for testing existence below a fixed cutoff, one can include all three, because they cannot interfere with any other prime's chosen row. They leave the following 43 targets:
```
2,6,12,20,24,26,30,36,42,44,50,54,60,62,66,72,74,80,86,90,92,96,
102,104,110,116,120,122,126,132,134,140,150,152,156,162,164,170,
174,180,186,192,194.
```

Use a state (uncovered targets, spent primes). If an uncovered target has no row at any unspent prime, fail. Otherwise choose a target with the fewest remaining rows, and try every one of its rows, removing its covered targets and spending its prime. This is exhaustive because some allowed row must cover the chosen target. Memoizing a failed state is sound: its entire future depends only on these two coordinates.

Two exact capacity checks make the certificate smaller. For each unspent prime take its maximum possible uncovered **count**, then sum over primes; fail if the sum is below the number of uncovered targets. Repeat the same check using any nonnegative integer weights on the named targets. It is an upper bound because overlap between chosen rows cannot increase the union value. With the reproduced weighting the 67 search returns no cover after 243,748 node visits. The count-only version independently returns no cover after 2,677,601 node visits.

```js
const P=[7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67];
const V=[0,14,32,56,84,114,144,146,176,182,200];
const U=Array.from({length:101},(_,i)=>2*i).filter(t=>!V.includes(t)&&t%3!==1&&t%5!==3);
const w=[20526,27242,5898,12145,6562,22213,24513,19840,27351,20324,
 31258,21317,27059,35976,40808,26261,36062,21089,37987,39582,26743,
 23241,38586,31449,34946,27289,22514,26356,31117,21570,27666,16238,
 20922,13903,12781,21037,12243,23582,26576,4479,21397,4531,6824];
const bits=U.map((_,i)=>1n<<BigInt(i));
const R=P.map((p,j)=>Array.from({length:p},(_,a)=>a)
 .filter(a=>!V.some(t=>t%p===a))
 .map(a=>[j,U.reduce((m,t,i)=>t%p===a?m|bits[i]:m,0n)])
 .filter(([,m])=>m));
const L=bits.map(b=>R.flat().filter(([,m])=>b&m));
const weight=(m,W)=>bits.reduce((s,b,i)=>s+((m&b)?W[i]:0),0);
const one=bits.map(()=>1), failed=new Set();
function exact(left,used){
 if(!left)return true;
 const key=left+":"+used;if(failed.has(key))return false;
 for(const W of [one,w]){
   let room=0;
   for(let j=0;j<P.length;j++)if(!(used>>j&1)){
      room+=Math.max(0,...R[j].map(([,m])=>weight(left&m,W)));
   }
   if(room<weight(left,W))return false;
 }
 let opts=null;
 for(let i=0;i<U.length;i++)if(left&bits[i]){
   const acts=L[i].filter(([j])=>!(used>>j&1));
   if(!acts.length)return false;
   if(!opts||acts.length<opts.length){opts=acts;if(acts.length===1)break;}
 }
 opts.sort((a,b)=>weight(left&b[1],w)-weight(left&a[1],w)||a[0]-b[0]);
 for(const[j,m]of opts)if(exact(left&~m,used|(1<<j)))return true;
 failed.add(key);return false;
}
if(exact((1n<<BigInt(U.length))-1n,0))throw Error("67 unexpectedly suffices");
const certified=[
 [2,1],[3,2],[5,2],[7,2],[11,6],[13,2],[17,14],[19,2],[23,21],[29,25],
 [31,21],[37,31],[41,31],[43,13],[47,28],[53,27],[59,15],[61,19],[67,48],[71,52]
];
for(let t=0;t<=200;t++){
 if(certified.some(([p,a])=>(a+t)%p===0)===V.includes(t))throw Error("71 witness");
}
```

Archive transfers: the [span-first census](https://github.com/eliottcassidy2000/math/blob/7fa172d8327c9bf0a810c100544b773333ba45a5/research/shannon-gilbreath-score-six-shortest-tapes-and-prime-adjacency.md) fixes the protected tape before optimizing the progression; the [weighted loss certificate](https://github.com/eliottcassidy2000/math/blob/cd5602574d3d841a702adc3b8e12dc5d86f6d717/research/gilbreath-adversarial-loss-selector-cuts-depth-fourteen.md) distinguishes finding weights from verifying them; the [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) keeps each congruence choice attached to its actual prime. The sharp fence threshold is not a verified consecutive-prime block.
