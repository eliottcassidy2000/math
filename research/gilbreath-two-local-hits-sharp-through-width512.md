# Three Pascal blocks: the one-hit and two-hit tariffs separate at larger widths

This extends the [two marked hits at width 32](https://github.com/eliottcassidy2000/math/blob/2d186ae81fd85368559888610e66525f8341be82/research/gilbreath-three-mixed-masks-two-hits-width32.md) and contrasts the [repeated third letter](https://github.com/eliottcassidy2000/math/blob/5bb668b32ee1506c004315c183be575ba6f6963c/research/gilbreath-afa-forced-primorial-ratio-optimization.md). The domain is a synthetic gap tape with integer letters and common positive even C,K, and with C nonzero modulo 3. No claim about an actual consecutive-prime run follows, nor is this the independently variable marked-gap model.

Let b=2k be the width. The three blocks are (C+K,C)^k, b copies of H=C+5K, and (C+dK,C)^k. The first left cone sees no cell of the third block: its depth-b value is 4K, with earlier positive-depth values K,0,…,0. Thus a first exceedance of the starting gap at depth b is equivalent to 8K>H. Starting a second cone at the middle block, all positive depths below b vanish and the value at b is |d−5|K. Since H>5K, a second local exceedance is exactly (d−5)K>H. Neither local test alone certifies the joined wheel.

The mod-3 walk forces d≡1 mod 3. Indeed the normalized steps for a viable alternating block with a unit filler must alternate +1 and −1; the constant middle block must have step zero. In particular K is a unit mod 3. The full block forces P|H, where P is the product of primes at most b+1: b+1 consecutive terms of a nonzero progression would fill any such wheel.

**One hit.** With letter 4, the sharp minimum cap equals P at widths 16,32,64,128,256. Attainment uses the first K returned by the replay at H=P; the first four widths have 1,20,9,1232 such K, respectively. Their second local cone has depth-b value K and does not exceed H.

**Two hits.** At widths 64,128,256,512 the exact cap is P+8K, always at H=P and d=13. It is strictly greater than 2P and less than 19P/8. At width 64 the exact cap is 236521249174619614635430. The respective first successful scale indices, measured from floor(P/(8Q)) in units of Q, are 23,9,69,19. Here Q is the product of primes whose only admissible scale residue is zero, evaluated at the specified H and d. The gap above 2P is at most eight times that index times Q. No claim of an asymptotic bound or attainability at every width is made.

The cap proof needs only the restricted bank: a two-hit cap is H+(d−5)K>2H, so a witness below 19P/8 forces H=P in any contender. Since 5K<H and d≡1 mod 3, d≥13. If d≥16, the first-hit inequality K>H/8 gives cap>19P/8. The remaining letter 13 has cap increasing strictly in K. The replay checks every earlier feasible K in its exact residue bank; it uses no numerical optimizer or primality transform. The same argument applies whether the normalized middle block is viewed before or after translation, but every residue set is accumulated at the physical seam.

## Exact integer replay

```js
function primes(n){return Array.from({length:n-1},(_,j)=>j+2).filter(p=>{for(let x=2;x*x<=p;x++)if(p%x===0)return false;return true;});}
function bank(b,d,H){
 let Q=1n, B=[];
 for(const p of primes(3*b+1)){
  const h=Number(H%BigInt(p)), good=[];
  for(let k=0;k<p;k++){
   const c=(h-5*k+5*p)%p;
   if(p===3&&c===0) continue;
   let x=0,S=new Set([0]);
   for(let i=0;i<3*b;i++){x=(x+(i<b?c+k*(1-i%2):i<2*b?h:c+d*k*(1-i%2)))%p;S.add(x);}
   if(S.size<p)good.push(k);
  }
  if(good.length===1 && good[0]===0) Q*=BigInt(p);
  else if(good.length<p) B.push([p,good]);
 }
 B.sort((a,b)=>a[1].length/a[0]-b[1].length/b[0]);
 return [Q,B];
}
function primorial(b){return primes(b+1).reduce((a,p)=>a*BigInt(p),1n);}
function candidates(b,d,H,stop=Infinity){
 const [Q,B]=bank(b,d,H), T=[], R=B.map(([p,g])=>{
  const a=Number(Q%BigInt(p));
  return [BigInt(p),Array.from({length:p},(_,i)=>g.includes(a*i%p))];
 });
 for(let t=H/(8n*Q)+1n;5n*Q*t<H;t++){
  if(R.some(([p,g])=>!g[Number(t%p)]))continue;
  T.push(Q*t);
  if(T.length===stop)break;
 }
 return [Q,T];
}
for(const [b,n] of [[16,1],[32,20],[64,9],[128,1232],[256,1]]) {
 const P=primorial(b), [,T]=candidates(b,4,P,b===256?1:Infinity);
 if(T.length!==n) throw Error('one hit '+b);
}
for(const [b,j] of [[64,23n],[128,9n],[256,69n],[512,19n]]) {
 const P=primorial(b),[Q,[K]]=candidates(b,13,P,1);
 const cap=P+8n*K;
 if(K/Q-P/(8n*Q)!==j||8n*cap>=19n*P||cap<=2n*P)throw Error('two hits '+b);
 if(b===64&&cap!==236521249174619614635430n)throw Error('cap');
}
```

Each bank tests all residues for each prime through 3b+1, enough by cardinality. It then enforces all banks together on a single K. An allowed origin exists by CRT, using a missing residue in each wheel. This does not force prime endpoints, much less exclude intervening primes.

## Archive cross-checks

- [Marked first hit versus first two-arm meeting](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-first-hit-versus-disjoint-late-table-join.md): retain a separate starting height per cone. A pass at the original left mark need not pass on the middle mark.
- [Free cap versus translated shape](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/free-wheel-cap-versus-common-pattern-translation.md): translate both alternating pieces by the cumulative physical prefix before taking their union. The per-block minima cannot be added.
- [Common-wheel switch cubes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-wheel-switch-cubes-and-three-way-sieve-coupling.md): joint union rather than a collection of admissible corners. Here 8K>H remains unchanged when the third letter moves, so a difference between joint optima can be assigned unambiguously to the retained second mark and joint wheel.
