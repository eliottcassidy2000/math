# An intrinsic zero guard removes the logarithmic word-width loss

The [shared-guard late-failure model](https://github.com/eliottcassidy2000/math/blob/fdd02837afdb35209193c5930b7b57afcb19d02c/research/gilbreath-two-term-growth-with-polylog-local-normality.md) keeps the two-term site growth, but modifying a de Bruijn cycle to create the guard perturbs its local word counts. No modification is necessary: **a binary de Bruijn cycle of order k already contains k consecutive zeros**. Align that run with the common guard addresses.

For either of the same fixed wheels, the exact prime prefix through 19,999,999 and the two-term synthetic growth are preserved:

    a_n = n log n + n log log n + O(n sqrt(log log n)).

The first synthetic failure can still be arbitrarily late and every gap is asymptotic to log n, including the failing gap. Set L=log₂ log n. For **any prescribed** ω(L)→∞, there is a continuation on which all b-words at shallow depth d are relatively fair with error o(1) for b+d≤L−ω(L), in every window of at least (log n)² starts in [n/2,n]. A single choice of period schedule establishes this for the given ω; this does not assert one tape works simultaneously for all diverging functions or that constant loss suffices.

## Rotate, do not edit

Keep the pinned slow ramps and their height bands h. Choose k_h=floor(h−η(h)) and P_h=2^k_h, with η(h)→∞ and 0<η(h)≤h/2. For the assertion use, for example, a nondecreasing diverging minorant ω₀≤ω and take η(h)=min(h/2,ω₀(h/2)/2) at large h. Then k_h=h−η(h)+O(1). At each large height band take an unmodified cyclic de Bruijn word of order k_h and rotate its k_h-zero run to start at residue zero. The short ramps and their margins still have addresses in an initial interval of length O(sqrt(h)+1) modulo P_h: the power-of-two part of every starting address is a multiple of P_h. The guard for either adjoining height band is thus contained in its own intrinsic zero run. Ignore finitely many early bands, as in the pinned construction. No extra clipping is introduced.

The clipped-period estimate used at the failing edge still costs O(P_h) per height band, since the same bounded-popcount clipping addresses and a dyadic period are retained. The sum up to h is o(2^h): divide by 2^h, use geometric decay far below h and the uniform small factor 2^(-η) on the remaining bands. This is all the marked pulse argument needs. The bounded site modulation does not change the growth or gap estimates. Thus the old late-failure mechanism transfers without charging either the individual ramps or any additional coding correction.

## Use the count of a word, not the length of its period

For b+d+1≤k_h the map from local site bits to the b output parity bits at depth d is onto: the rightmost site coordinate enters the successive differences with coefficient one. Consequently each full period contains exactly P_h·2^(-b) copies of each output word, also after adding the plateau's fixed parity. A partial period has *at most* P_h·2^(-b) copies, so its absolute discrepancy is at most that same quantity, not P_h.

At large n the interval [n/2,n] meets only a bounded number of plateaus and joins, as in the shared-guard proof. Discard O(L) starts whose supports touch their ramps or seams. On each remaining piece split into full periods and at most a bounded number of partial periods. For W consecutive starts the absolute error for any fixed word is

    O(P_max·2^(-b) + L),

where P_max is the largest active coding period in the window. Therefore the relative error is O((P_max + L·2^b)/W). Here h=L+O(1), P_max=o(log n), and b≤L. The error tends to zero uniformly at W≥(log n)². The choice of η ensures b+d+1≤k_h on every touched band for all sufficiently large n. No statistical independence of adjacent words is required.

The [exact deep-strip cancellation](https://github.com/eliottcassidy2000/math/blob/266c296d641171bfb8200ea800094851e68b7e7b/research/gilbreath-local-normality-vanishing-cube-tests-before-pulse.md) persists: at the same pre-pulse endpoint the newest floor(n/3) raw parities lie in one plateau of dyadic period P_h. Pairing submasks gives zero driver parity from depth P_h through floor(n/4), and two adjacent dyadic blocks of length at least P_h up to n/8 still agree. This does not assert such deep cancellation on actual consecutive primes. It shows the local tests can consume almost their entire logarithmic word budget and still miss the aligned deep control.

## Finite replay

Checks 199 order/width/depth configurations for the intrinsic guard, exact period counts and the sharper partial-period inequality. The inherited growth and late failure are analytic deductions from the pinned construction, not claims of the replay.

```js
console.log((()=>{
function cyclicDeBruijn(k) {
  const a=Array(2*k+1).fill(0),w=[];
  function visit(t,p){
    if(t>k){if(k%p===0)w.push(...a.slice(1,p+1));return}
    a[t]=a[t-p];visit(t+1,p);
    for(let j=a[t-p]+1;j<2;j++){a[t]=j;visit(t+1,t)}
  }
  visit(1,1);return w;
}
let tests=0;
for(let k=3;k<=11;k++){
 const P=1<<k,orig=cyclicDeBruijn(k);
 const zero=orig.findIndex((_,i)=>Array.from({length:k},(_,j)=>orig[(i+j)%P]).every(x=>x===0));
 if(zero<0)throw Error("zero window");
 const w=Array.from({length:P},(_,i)=>orig[(zero+i)%P]);
 if(w.slice(0,k).some(Boolean))throw Error("guard");
 for(let d=0;d<=5;d++)for(let b=1;b+d+1<=k;b++){
  const C=new Uint32Array(1<<b),A=[];
  for(let i=0;i<P;i++){
   let v=Array.from({length:b+d+1},(_,j)=>w[(i+j)%P]);
   for(let j=0;j<=d;j++)v=v.slice(1).map((x,h)=>x^v[h]);
   const t=v.reduce((u,x)=>2*u+x,0);C[t]++;A.push(t);
  }
  if(C.some(x=>x!==P/2**b))throw Error("exact period");
  for(let s=0;s<P;s+=Math.max(1,P>>4)){
   const E=new Uint32Array(1<<b),r=(3*s+7)%P;
   for(let j=0;j<r;j++)E[A[(s+j)%P]]++;
   if(E.some(x=>x>P/2**b||Math.abs(x-r/2**b)>P/2**b))throw Error("partial period");
  }
  tests++;
 }
}
return tests;
})())
```
