# Cross-odd-count dominance reduces the 24-step least-counterexample congruence bank

2026-12-24. Extend [canonical inverse receipts for a least ordinary Collatz counterexample](https://github.com/eliottcassidy2000/each-problem/commit/ddcfb9936cc45dfff82ee1c61a70c61f7fb5fdba) from equal odd count to all smaller odd counts.

**Result.** If a least nonconvergent positive integer n>27 exists, its first 24 shortcut parity word lies in a bank of at most **172,868** named classes modulo 2^24 (1.03037% of all classes), reduced from 234,156 in the same-odd-count plus affine-descent bank. This is an exact finite exclusion for a hypothetical least counterexample, not convergence or an upper density for all nonconvergent integers.

## Exact dominance and physical height cutoff

A canonical forward prefix of length h and k odds gives y=(3^k n+C)/2^h. Its inverse cylinder for y is r mod3^k. For every j<k, look up the canonical receipt of j odds on the forced residue r mod3^j. It has length l and intercept numerator B. If

    D=2^{h-l}3^j−3^k>0

then necessarily l<h, and the competing inverse endpoint x is an actual positive integer (all legal inverse E,O operations preserve positivity). With U=C−2^{h-l}B,

    x=(3^k n+U)/(2^{h-l}3^j).
    x<n iff D n > U.

For a conservative positivity-and-drop cutoff use max(0,floor(U/D),floor(−U/3^k)). This guarantees strict positivity and strict drop for any integer n above it, even without the positivity observation. The competing receipt can be selected from the whole canonical bank regardless of its own forward-prefix survival flag. It is the ability to reach y from a smaller positive ancestor that matters.

Because j<k, the address of the competitor is forced, with no unknown ternary lift; this is why the procedure avoids an invalid independence assumption. The strict multiplier inequality only scans canonical receipts of shorter length, already generated at earlier layers. The equal-slope case cannot occur for different j by unique factorization. A noncanonical or physically rejected forward prefix excludes every extension, so propagate its alive flag even while retaining its record for potential rival use.

## Census

Use the source min-plus generation (shortest receipt per k,r, then largest intercept). For each selected current receipt compute the new cross-odd dominance test for every j<k. Keep its alive flag only if its predecessor's flag was true, all forward-prefix multipliers ascend, and no new competitor exists. The earlier exact affine cutoff for dropping multipliers is 24 through h=24; same-odd canonicality holds because k<=24<2n. The largest extra rival cutoff obtained is 27 (first at h=23).

|h|source ascending canonical|after cross-odd dominance|new direct exclusions at layer|maximum extra cutoff|
|---:|---:|---:|---:|---:|
|19|12194|8463|730|16|
|20|22244|15870|441|16|
|21|38019|28147|398|16|
|22|75969|52176|4081|16|
|23|137657|97978|1467|27|
|24|234156|172868|1215|27|

Full replay below uses exact BigInt for the potentially large cross-odd products. Original word numerators and residue updates through 24 are safely represented as Number, as in the source.

```js
const H=24,Q=Array.from({length:H+1},(_,i)=>3**i),
bank=Array.from({length:H+1},()=>new Map);
let layer=Array.from({length:H+1},()=>new Map);
layer[0].set(0,[0,true,true]);bank[0].set(0,[0,0]);let maxCut=0;
for(let h=1;h<=H;h++){
 let nxt=Array.from({length:H+1},()=>new Map);
 function put(k,r,c,asc,alive){
   if(bank[k].has(r))return;
   let a=nxt[k].get(r);
   if(!a||c>a[0])nxt[k].set(r,[c,asc,alive]);
 }
 for(let k=0;k<h;k++)for(let [r,[c,asc,alive]] of layer[k]){
   if(k)put(k,r%2?(r+Q[k])/2:r/2,c,asc&&Q[k]>2**h,alive);
   let t=3*r+1;
   put(k+1,t%2?(t+Q[k+1])/2:t/2,3*c+2**(h-1),asc&&Q[k+1]>2**h,alive);
 }
 let count=0,asc=0,live=0,newElim=0;
 for(let k=1;k<=h;k++)for(let [r,z] of nxt[k]){
   count++;if(z[1])asc++;if(!z[1])z[2]=false;
   if(z[2]){
     let best=Infinity;
     for(let j=0;j<k;j++){
       let v=bank[j].get(r%Q[j]);if(!v)continue;
       let [l,B]=v;
       let f=1n<<BigInt(h-l),D=f*BigInt(Q[j])-BigInt(Q[k]);
       if(D<=0n)continue;
       let U=BigInt(z[0])-f*BigInt(B);
       let cut=Number([0n,U>0n?U/D:0n,U<0n?-U/BigInt(Q[k]):0n].reduce((a,b)=>a>b?a:b));
       best=Math.min(best,cut);
     }
     if(best<Infinity){z[2]=false;newElim++;maxCut=Math.max(maxCut,best)}
   }
   if(z[2])live++;
 }
 for(let k=1;k<=h;k++)for(let [r,z] of nxt[k])bank[k].set(r,[h,z[0]]);
 console.log(h,count,asc,live,newElim,maxCut);layer=nxt;
 if(h===24&&(live!==172868||maxCut!==27||asc!==234156))throw Error("census");
}
```

Archive lenses: [far-peel threshold refactor](https://github.com/eliottcassidy2000/math/commit/052c336b4722f6fa84ec5e1f045c11fc9098da19), [CRT multiplication-permutation law](https://github.com/eliottcassidy2000/math/commit/7b4483d37bd4fde1a8e3552488e614313ed3f44f), and the [inverse quadratic first-shrink law](https://github.com/eliottcassidy2000/math/commit/048e2f8dbb85c166c862425deb779e5a438ec576). Here the comparison uses the literal residue rather than an averaged Haar target. Next: competitors with j>k need a bank of all possible lifts of r to 3^j or an extra physical ternary seed restriction. That is distinct from the fully forced descending-odd-count check. No proof ordinary Collatz.
