# Exact commuting Hamilton switch radius for an even two-prime order

This sharpens [Cauchy's composite commuting-orbit theorem](../results/cauchy_lovasz_composite_commuting_orbit_witness_bound_20261210.md) on one full family. Let the order of the common cyclic orbit action have radical 2p, with p odd. In the same marked abelian voltage problem, write G for the quotient by the subgroup to escape, and suppose G is nonzero. The sharp universal witness size is **six if G has an element of order four, and four otherwise**. The witness is a subset of the alternatives in the original successful choice. This is a statement about the commuting post-tour setup, not general vertex-transitive Hamiltonicity.

## Return and marks

The centralizer of the base full cycle consists of its powers. Number positions modulo mn for orbit order m and n orbits. The switched successor is x ↦ x+1+n a_(x mod n). Its n-step return is translation by 1+Σa_i on a fiber of size m. The two Hamilton tests are therefore Σa_i even and Σa_i ≠ −1 mod p. Write w_i ∈ G for a switched orbit's net voltage change. The base is inside the subgroup, and abelian summation makes escape precisely Σw_i ≠ 0.

## The upper bound and what forces order four

Start with an inclusion-minimal successful set S. Its odd-exponent sites come in an even number. Group them into arbitrary pairs, leaving each even-exponent site as a singleton. Each group is one block with even exponent. Keep its exponent mod p and its total mark. Any union of blocks is automatically legal at 2.

Here is the useful form of the one-prime argument. If an escaping set of blocks has no successful singleton or pair, a block with nonzero mark must have exponent −1 mod p. It cannot coexist with a zero-mark block of nonzero exponent, since their pair would succeed. A zero-mark block of exponent zero can be removed. In our inclusion-minimal set it is therefore absent. All remaining exponents are −1, all marks are nonzero, and every pair is legal and has mark zero. There must be at least three blocks. Pair relations force all marks to be the same h≠0 with 2h=0. Any triple is legal at p and has mark h. In particular any successful set has a successful union of at most three blocks, costing at most six sites.

If a minimal S costs more than four sites, that argument works for **every** pairing of odd sites. Every pairing must give exactly three blocks, each of mark h equal to the total mark of S. There must be at least four odd sites: with at most two, three blocks cover at most four sites. Any two odd sites i,j can be paired together, so w_i+w_j=h for every distinct odd pair. Comparing pairs shows that all odd marks equal a single w with 2w=h≠0 and 4w=0. Thus G has an element of order four. This proves the stronger upper bound of four when G has no such element, even if it has many involutions.

In fact the proof identifies both long minimal shapes. Six sites must be all odd; five must be four odd and one even. All odd exponents are −1/2 mod p because every pair has exponent −1, and all odd marks are the same order-four w. In the five-site shape the even exponent is −1 mod p and its mark is 2w. Conversely both profiles are minimal: the odd subset size must be even, a bare pair fails at p, and a four-site choice (four odd sites, or any smaller legal choice including the even singleton) has zero mark whenever it is legal. More explicitly, the only proper possibilities in the five-site case that can pass at p are four odd sites or two odd sites and the even site; their marks are both 4w.

## Sharpness and genuine Cayley controls

For each m with radical 2p, take the same alternative exponent a on every orbit, odd with a ≡ −1/2 mod p. This a is a unit mod m, so any cycle cover in the two-step directed Cayley graph on Z/(mn), with steps 1 and 1+na, picks the alternative on an entire orbit or not at all: on composing with the inverse base successor, the alternative is one m-cycle on each orbit.

* If G contains an order-four w, use six orbits each marked w. Odd switch counts fail at 2, two fail at p, four cancel the marks, and six succeed. Arbitrary orbit marks can be realized by putting the desired mark on just one alternative arc of each orbit.
* For any nonzero G use four orbits, with a single orbit marked nonzero. All nonempty proper counts fail at 2 or p, while the set of four escapes. Thus the bound four is sharp for every nonzero G without order four.

There are also examples with *both the base and lift Cayley*. For the six case give the second generator voltage 1 in the cyclic group of order 4m, and the first voltage 0; each whole orbit then has mark m of order four. For the four case use the cyclic group of order 5m; the orbit mark has order five. For example at m=6 the first base is Z/36 with steps 1 and 7. The exact obstruction is the order-four mark on a whole orbit, not just the presence of 2-torsion in the deck group.

## Exact replay

The following checks the actual switched successors, independently of the proof's one-return formula, and finds the exact minimal weights in both Cayley constructions for ten different orders.

```js
const run = function run(){
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 function witness(m,n,a,M){let best=Infinity;
 for(let mask=1;mask<(1<<n);mask++){ let x=0,w=0,c=0;for(let i=0;i<n;i++)if(mask>>i&1){x+=a;w+=m;c++;}
 const seen=new Set();let u=0;
 do {seen.add(u);u=(u+1+n*(mask>>(u%n)&1)*a)%(m*n);} while(!seen.has(u));
 if((seen.size===m*n)!==(gcd(1+x,m)===1))throw Error("return");
 if(seen.size===m*n&&w%M)best=Math.min(best,c);
 }return best;}
 for(const m of [6,10,12,14,18,22,26,50,54,98]){
  let p=3;while(m%p)p+=2;
  const a=Array.from({length:m},(_,i)=>i).find(i=>i%2===1&&(1+2*i)%p===0);
  if(witness(m,6,a,4*m)!==6 ||witness(m,4,a,5*m)!==4)throw Error("sharp");
 }
 return "20 Cayley controls: actual successors match the return, with exact minima six and four.";
};
console.log(run());
```