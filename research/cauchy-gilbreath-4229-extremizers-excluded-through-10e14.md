# No small-error 4229 extremizer through 10^14, even as a prime tuple

The [exact admissibility frontier](https://github.com/eliottcassidy2000/math/blob/2031ae224e998ea8bcf866fd17dbe8463bb59c26/research/cauchy-gilbreath-4229-motif-exact-small-error-frontier.md) leaves only 1, 3, 1, 8 longest words at the four error budgets for even gaps up to 14, and 1, 2, 1, 3 for the narrower alphabet {2,6,10,14}. I tested all their translates for 23 < start ≤ 100,000,000,000,000. **None has all its required positions prime, even without demanding adjacency.**

## Certificate and counts

For each word, write A for its partial sums including zero and the last sum. Enumerate every possible start class r modulo 23# by demanding r+a nonzero modulo every prime ≤23 for every a∈A. Incremental CRT enumeration never skips a class: lifting one class modulo M to M p tests each r+jM exactly once. For each retained class, write start=r+23#·t. For each prime p in [29,197], sieve t by the forbidden classes t≡−(r+a)/(23#) mod p. Starts at most 197 bypass that sieve so that a marked prime does not rule itself out. Every remaining translate contains at least one marked odd integer m with 2^(m−1)≠1 mod m, an exact compositeness certificate by Fermat's little theorem. There is no appeal to any probabilistic primality-test bound; a Fermat pseudoprime could only increase the number of survivors, which is zero.

```
 alphabet         errors  length  words  CRT classes*   after sieve  after Fermat
 all even ≤14        0      14      1       240           58488            0
                     1      17      3       140            6518            0
                     2      22      1        42             117            0
                     3      24      8       213             157            0
 {2,6,10,14}         0      14      1       240           58488            0
                     1      17      2        44            2200            0
                     2      19      1        14             282            0
                     3      21      3        31             206            0
```
*Summed over distinct literal words within each row. The same word or start can recur across rows. The final marked prime is allowed beyond 10^14, since this is a bound on the starting position. All arithmetic on residue indices fits below 2^53; Fermat modular powers use exact integers.

Thus for consecutive primes in this start range the bounds improve by at least one gap: (13,16,21,23) and (13,16,18,20). These need not be the actual maxima; the separate direct scan through 10^7 found (10,11,12,14).

## The precise conditional limit

Under Dickson's conjecture for admissible linear forms, every listed extremal word occurs infinitely often as *consecutive* prime gaps. This uses the standard [marked prime versus forced-composite offsets construction](https://files.sciengine.com/pdfs/1674-7283/JeKHzPeu5RBji4wjt.pdf#page=3): for every unmarked integer offset b between 0 and max(A), choose its own prime q_b larger than the span. Set the start congruent to −b modulo q_b, then combine the conditions by CRT. In the resulting progression every unmarked location is composite once the terms exceed the guard primes. None of these guard primes divides a required mark because 0<|a−b|<q_b. For other primes, the progression multiplier is invertible and the original offset set is admissible. Dickson applied to the required forms gives the conditional claim. This separates a finite exclusion at named starts from a conditional infinite result, and neither establishes the full Gilbreath wall.

## Reused archive mechanisms

- [Hardy's rotated motif census](https://github.com/eliottcassidy2000/math/blob/0096a4649555e19a94b2716f2731bf0c111d9247/research/hardy-gilbreath-rotating-30-gap-blocks.md) tests the weaker all-mark-prime property first; its failure automatically excludes consecutive primes.
- [Mixed-wheel circular decoding](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/mixed-wheel-circular-window-decoding.md) retains a common named solution across modular tests. Here a single CRT start—not independently possible translated blocks—is the unit of the sieve.
- [The repunit column rail](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/prime_quartet_27_41_marked_1009_repunit_20261208.md) distinguishes a congruence ruling out an index from one composite witness. In this scan small-prime marking acts on the progression parameter t; only afterwards do Fermat witnesses act on actual marked values.

## Standalone JavaScript replay

```js
function prefixes(H,B,N){
 const D=[2,10,2,10,6],P=[3,5,7,11,13,17,19,23],mask=P.map(p=>(1<<p)-1),W=[];
 let count=0, best=null, all=[];
 function f(u,r,b,A,phase) {
  if(W.length===N){count++;all.push([...W]);if(best===null){best={W:[...W],phase,span:u,counts:A.map((x,i)=>P[i]-x.toString(2).replaceAll("0","").length)};}return;}
  for(const h of H){
   const c=(h!==D[r])?1:0;if(c>b)continue;
   const v=u+h,Z=[];let good=true;
   for(let i=0;i<P.length;i++){Z[i]=A[i]|(1<<(v%P[i]));if(Z[i]===mask[i]){good=false;break;}}
   if(good){W.push(h);f(v,(r+1)%5,b-c,Z,phase);W.pop();}
  }
 }
 for(let a=0;a<5;a++)f(0,a,B,P.map(()=>1),a);
 return {count,best,all};
}
const P=[2,3,5,7,11,13,17,19,23],Q=[];
for(let p=29;p<=197;p+=2)if(!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>p%q===0))Q.push(p);
function wheel(A){let R=[0],M=1;for(const p of P){const B=new Set(A.map(x=>x%p));R=R.flatMap(r=>Array.from({length:p},(_,j)=>r+j*M).filter(x=>!B.has((p-x%p)%p)));M*=p;}return [R,M];}
function pow2(n){let a=2n,b=n-1n,y=1n;while(b){if(b&1n)y=(y*a)%n;b>>=1n;if(b)a=a*a%n;}return y;}
function scan(W,X){
 const A=[0];for(const g of W)A.push(A.at(-1)+g);const [R,M]=wheel(A);let candidates=0,survivors=[];
 const F=Q.map(p=>{let inv=1;while(inv*(M%p)%p!==1)inv++;return [p,inv,[...new Set(A.map(x=>x%p))]];});
 for(const r of R){
  const L=Math.floor((X-r)/M),I=new Uint8Array(L+1);
  for(const [p,inv,S] of F)for(const a of S){
   const b=(p-(r+a)%p)*inv%p;
   for(let j=b;j<=L;j+=p)if(r+j*M>197)I[j]=1;
  }
  for(let k=0;k<=L;k++)if(!I[k]&&r+k*M>23){
   const n=r+k*M;candidates++;
   if(A.every(a=>pow2(BigInt(n+a))===1n))survivors.push(n);
  }
 }
 return [R.length,candidates,survivors];
}
const schemes=[[[2,4,6,8,10,12,14],[14,17,22,24]],[[2,6,10,14],[14,17,19,21]]];
let ledger=[];for(const [H,C] of schemes)for(let b=0;b<4;b++){
 const W=[...new Map(prefixes(H,b,C[b]).all.map(w=>[w.join(),w])).values()];
 let slots=0,candidates=0,survivors=[];
 for(const w of W){const [c,j,R]=scan(w,1e14);slots+=c;candidates+=j;survivors.push(...R.map(n=>[n,w]));}
 ledger.push([H.length,b,C[b],W.length,slots,candidates,survivors]);
}
if(ledger.some(a=>a.at(-1).length))throw Error('survivor');
console.log(JSON.stringify(ledger));
```
