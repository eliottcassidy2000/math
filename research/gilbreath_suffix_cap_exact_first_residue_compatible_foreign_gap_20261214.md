# Under suffix dominance all foreign endpoint lifts lie on one affine ray

Combine [Riemann's suffix-mass envelope](https://github.com/eliottcassidy2000/math/blob/f9709104ff4ac250a0115092011b2add5dc82baf/research/gilbreath_terminal_fold_exact_suffix_mass_envelope_20261214.md), [Hadamard's exact height-one basin](https://github.com/eliottcassidy2000/math/blob/a4908fdaa3a70ea905474865d663562e81a4ce16/research/gilbreath_exact_suffix_budget_full_height_one_basin_20261214.md), and [Kaczynski's ray modulus](https://github.com/eliottcassidy2000/math/blob/d5a830ae9cc80197dbcfb22501022f55be8ee4dc/research/gilbreath_endpoint_ray_exact_modulus_and_minimum_prime_suffix_20261214.md). Together they remove trial-gap enumeration at *every* precision when the prefix passes the suffix test.

Let \(D=(d_0,\ldots,d_{m-1})\) be the even drivers, with sum \(S\), followed by previous odd wall height 1. Assume each driver is at most 2 plus the sum of those after it. Let \(g\) be the actual new even gap, with height 1. On its trace including the final fold, let \(G\) be the gcd of the positive output heights at strictly decreasing comparisons (where the input lies below the driver), or zero if none, and \(E\) their sum.

For any dyadic chart modulus \(H\ge4\) and any input lock \(L\) divisible by \(H\), the foreign even gaps with the same situated chart modulo \(H\) and \(z\equiv g\bmod L\) are:
- **None** if \(H\nmid 2G\).
- **Exactly one progression** otherwise, starting at the first \(z>S+2\) in the class \(g\bmod L\), with common difference \(L\). Their exact heights are \(z-S-1\).

When \(L=2H\), they change the next lift bit iff \(2E\equiv H\bmod 2H\). Thus a truly foreign gap cannot hide in a bounded in-chart branch when suffix dominance holds. In particular, the first possible foreign trial gap is explicit even if primality is not imposed.

## Proof

The interior maximum over even launches \(0\le z\le B\), for \(B\ge S\) even, is exactly
\[
 \max\left\{B-S,\ \max_j\left(d_j-\sum_{k>j}d_k\right)\right\}
\]
(using 0 for the empty contribution). Iterating the elementary upper bound \(x\mapsto\max(d,x-d)\) on interval maxima gives the upper bound. The first term is realized by the even endpoint \(B\) along the forward affine branch. A positive term at \(j\) is realized by the launch \(\sum_{k<j}d_k\): earlier folds reach zero at \(j\), then its driver exceeds the remaining mass so all later folds subtract. In particular all \(z\le S+2\) have final even arrival 0 or 2, hence exact apex 1. All \(z>S+2\) have every fold forward and apex \(z-S-1>1\). If suffix dominance fails, a prefix sum realizes a foreign height even below \(S+2\); no such simplification is asserted there.

For a forward trial and the supplied trace \(g\), the difference at each step evolves through the usual subtraction, except at a reflected fold of \(g\) where twice its output is added to the original trace. Every lock matches the input modulo \(H\); then all later residues match iff every such correction is divisible by \(H\), exactly \(H\mid2G\). The eventual difference is \(z-g-2E\). With \(L=2H\) and the lower chart matched, this changes the next bit precisely under the stated congruence. If \(G\ne0\), no finer modulus than its valuation permits a foreign candidate; if \(E=0\), no lift changes.

## Real-prime checks and archive routes

An independent streaming check through depth 32,768 found suffix overhang at most 2 everywhere, with equality except at depth one. The true gap was within \(S+2\) throughout. Among checked depths beyond 100 the greatest actual-gap to cap ratio was \(34/246\) after prime 1327, and the smallest cap was 100 after 577. The two minimal-displacement aliases previously found at depths 7 and 8 therefore come from the first affine candidate with the lock \(L=8\): gaps 12 and 14, respectively. This neither proves any later gap inequality nor assumes trial primeness selects the immediate successor.

The [same-address Collatz budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) keeps affine offsets, the [first-hit ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) distinguishes first and permitted hits, and the [last-gap contraction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-last-gap-quantized-contraction.md) keeps the exact reflection loss. Here all three fit in one test, but it is still conditional on a prefix height certificate, not a proof of Gilbreath.

Replay for 630 finite driver-and-gap boards:

```js
function gcd(x,y){while(y)[x,y]=[y,x%y];return x;}
function test(D,g){
 const S=D.reduce((a,b)=>a+b,0),R=S+2,drivers=[...D,1];
 const fold=x=>{const tape=[];let G=0,E=0;for(const a of drivers){let y=Math.abs(x-a);if(x<a){G=gcd(G,y);E+=y;}tape.push(y);x=y;}return {tape,G,E};};
 const b=fold(g);
 if(b.tape.at(-1)!==1)throw Error('g');
 for(const H of [4,8,16])for(const L of [H,2*H]){
  const first=g+L*Math.max(0,Math.floor((R-g)/L)+1);let seen=Infinity;
  for(let x=g%L;x<=R+2*L;x+=L){
   const w=fold(x),same=w.tape.every((v,i)=>(v-b.tape[i])%H===0),foreign=w.tape.at(-1)>1;
   if(same&&foreign){seen=Math.min(seen,x);if(w.tape.at(-1)!==x-S-1)throw Error('affine');}
   if((same&&foreign)!==(x>R&&(2*b.G)%H===0))throw Error('membership');
   if(L===2*H&&same&&foreign&&((w.tape.at(-1)-1)% (2*H)!==0)!==((2*b.E)%(2*H)!==0))throw Error('lift bit');
  }
  if(seen!==((2*b.G)%H===0?first:Infinity))throw Error('first');
 }
}
let count=0;
function gen(D,n){if(n){for(let j=0;j<=8;j+=2)gen([...D,j],n-1);return;}let S=0;for(let j=D.length-1;j>=0;j--){if(D[j]>S+2)return;S+=D[j];}
for(let g=0;g<=S+2;g+=2){test(D,g);count++;}}
for(let n=1;n<=4;n++)gen([],n);
console.log(count);
```

Prime streaming check:

```js
const lim=400000,N=32768,P=[],s=new Uint8Array(lim);for(let p=2;p<lim;p++)if(!s[p]){P.push(p);if(p*p<lim)for(let j=p*p;j<lim;j+=p)s[j]=1;}
let old=new Int32Array(N+1),a=new Int32Array(N+1);old[0]=1;let clean=0,dirty=0,maxD=0,short=0,fix=[],ratio=[0],mins=[],rel=[],counts={};
for(let n=1;n<=N;n++){let S=0,D=0,k=-1;for(let i=n-2;i>=0;i--){if(old[i]-S>D){D=old[i]-S;k=i;}S+=old[i];}counts[D]=(counts[D]??0)+1;let g=P[n+1]-P[n];if(D<=2){clean++;if(g>S+2)short++;if((g/(S+2))>ratio[0]&&n>100)ratio=[g/(S+2),n,g,S,P[n]];if(n>100&&(!mins.length||S<mins.at(-1)[0]))mins.push([S,n,g,P[n]]);}else{dirty++;if(fix.length<10)fix.push([n,D,k,g,S]);}maxD=Math.max(D,maxD);a[0]=g;for(let j=0;j<n;j++)a[j+1]=Math.abs(a[j]-old[j]);[old,a]=[a,old];}if(clean!==32768||dirty||short||maxD!==2||P[N+1]!==386119||ratio[1]!==216||mins.at(-1)[0]!==98)throw Error('prime audit');
console.log({clean,dirty,maxD,short,counts,ratio,mins});
```
