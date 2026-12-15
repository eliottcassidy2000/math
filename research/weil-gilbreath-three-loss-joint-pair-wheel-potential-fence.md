# A joint pair-wheel certificate for the odd three-loss prime span

**Update.** The final section raises the threshold to **134,481,952,500,340,121,146,560** by checking all surviving prime heights after a smaller initial wheel.

**First certificate.** Under the inherited actual-prime odd three-loss plateau hypotheses, the upper prime endpoint exceeds **129,501,139,444,362,196,816,778**. This is an exclusion for one hypothetical route only, not verification of Gilbreath up to that prime, and not a statement about arbitrary prime runs.

Use the [actual-prime pair decomposition](https://github.com/eliottcassidy2000/math/blob/3171171f95ad37dcabd47ce1cd7689c7ffd31858/research/gilbreath-three-loss-actual-prime-span-pair-wheel.md) and [ordered-pair synchronization](https://github.com/eliottcassidy2000/math/blob/86a9f430b82000dcc5b75a7c8ef642abdfed5f0c/research/gilbreath-three-loss-ordered-prime-pair-synchronization.md). Namely L=345744867380 consecutive gaps have half-gaps 1+Ht, t≥0, with H≥q=345744867421 and every prime factor of H at least q. Their primes are above the wheel primes through 97 by the latter note's 97,101 fence. Pair the L gaps into M=L/2 pairs; each costs c=t+u≥1, and the total span is 2L+2HΣc.

## Prune the parameter with the closed-form pair toll

If 3 does not divide H+2, minimum-cost pairs have nonzero drift mod 3 and no two can be consecutive (their three endpoints would hit every residue). So at least floor(M/2) repairs occur. Otherwise a minimum pair preserves its endpoint residue mod 3. A cost-two repair takes 2 to 1 (its displacement mod 3 is 2); two such repairs cannot be consecutive in the sequence of repairs. This is [the contemporaneous alternating-charge lemma](https://github.com/eliottcassidy2000/math/blob/7964585134d2ff271ef5178595bf765e7b4b4351/research/gilbreath-ternary-charge-two-repairs-alternate.md). With R repairs the extra cost is at least R+floor(R/2).

At a prime p not dividing H+2 the [ordered-run cap](https://github.com/eliottcassidy2000/math/blob/86a9f430b82000dcc5b75a7c8ef642abdfed5f0c/research/gilbreath-three-loss-ordered-prime-pair-synchronization.md) is j=max(r−2,p−1−r), r the inverse of H+2 mod p. Therefore R≥floor(M/(j+1)). If an odd prime through 19 fails to divide H+2 and 3 divides it, j≤17. This gives the stated bound T=2L+2q(M+floor(M/18)+floor(floor(M/18)/2)). The case 3∤H+2 gives an even larger bound. Otherwise H+2 is a multiple of W₀=4849845. Only values with 2L+2HM<T need further checking. They lie below q², so H must be prime. The same j-test applied at all odd primes through 97 leaves fifteen prime candidates.

## The graph retains the missing intermediate prime

For each of those fifteen H, take the prime p that gave its strongest ordered-run cap. The graph uses reduced residues modulo W=3p. A transition from x at cost c exists if the endpoint x+2(2+Hc) and the intermediate x+2(1+Ht) for some 0≤t≤c are both units. This allows all repairs, not only the minimum-cost ones. At each fixed endpoint pair retain the cheapest transition. Every pair of t,u reduces to their least nonnegative residues mod W, with sum at most 2W−2. If that sum is zero, use (W,0), since c was originally positive. This justifies truncating the cost menu without deleting any lower-bound-relevant edge.

Put A=10⁶ and choose k=ceil((T−2L)A/(2HM))+1. A checked vertex potential d satisfies d(y)−d(x)≤Ac−k on every edge; summing along the actual path gives AΣc≥kM−osc(d). The largest oscillation across the fifteen certificates is 1,849,067. The finite calculation below evaluates the integer bound ceil((kM−osc(d))/A) exactly and verifies 2L+2HΣc≥T on each survivor. The upper endpoint is strictly larger than the span because the starting prime is positive.

The graph device is distinct from the [105 wheel certificate](https://github.com/eliottcassidy2000/math/blob/e62f7ee4e17cd78ddd89875c70785cd41f97b4c1/research/gilbreath-three-loss-combined-105-wheel-single-residue.md): that higher threshold removes all but one class mod 105, whereas the present check gives a common floor also in the exceptional class. Three archive uses: [the Newton baseline](https://github.com/eliottcassidy2000/math/commit/85e6a75bae20cc66c92c557aa67f253d0acc2dcb) separates the unavoidable charge from repairs; [cycle-space robustness](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e) is not assumed here, since the needed certificate is a path potential; and the [periodic phase discriminants](https://github.com/eliottcassidy2000/math/blob/6d1dc270de41e46a8d4f2a75f0dd61491f332ab8/research/weil-berggren-shared-twist-edge-and-periodic-gilbreath-discriminants.md#the-same-address-test-on-an-actual-gilbreath-collar) motivate retaining common phase rather than multiplying marginal costs. No periodicity of the actual gap tape is required.

```js
const L=345744867380n,M=L/2n,q=345744867421n,W0=4849845n,A=1000000n;
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
const E=j=>{const R=M/BigInt(j+1);return R+R/2n};
const span=(h,c)=>2n*L+2n*h*c;
const T=span(q,M+E(17));
function prime(h) {
 if(h%2n===0n)return false;
 for(let k=3n;k*k<=h;k+=2n)if(h%k===0n)return false;
 return true;
}
function potential(h,p,k) {
 const W=3*p,H=Number(h%BigInt(W)),ok=i=>i%3!==0&&i%p!==0;
 const states=Array.from({length:W},(_,i)=>i).filter(ok),edges=[];
 for(const x of states) {
  const cheap=Array(W).fill(Infinity);
  // Canonical reductions need at most 2W−2, including the c=W representative.
  for(let c=1;c<=2*W-2;c++) {
   const y=(x+2*(2+H*c))%W;
   if(!ok(y)||cheap[y]<=c)continue;
   for(let t=0;t<=c;t++) if(ok((x+2*(1+H*t))%W)) {cheap[y]=c;break;}
  }
  for(const y of states)if(Number.isFinite(cheap[y]))edges.push([x,y,1000000*cheap[y]-k]);
 }
 const d=Array(W).fill(0);
 for(let i=0;i<states.length;i++) {
  let more=false;
  for(const [x,y,w] of edges)if(d[y]>d[x]+w){d[y]=d[x]+w;more=true;}
  if(!more){
   for(const [x,y,w] of edges)if(d[y]>d[x]+w)throw [x,y,w];
   return Math.max(...d)-Math.min(...d);
  }
 }
 throw [h,p,k];
}
let n=0,osc=0;
for(let h=((q+2n+W0-1n)/W0)*W0-2n;span(h,M)<T;h+=W0) {
 if(h%2n===0n)continue;
 let j=1000,pick=0;
 for(const p of P) {
  let x=Number((h+2n)%BigInt(p));if(!x)continue;
  let r=1;while(x*r%p!==1)r++;
  const jj=Math.max(r-2,p-1-r);if(jj<j){j=jj;pick=p;}
 }
 if(span(h,M+E(j))>=T||!prime(h))continue;
 const den=2n*h*M,k=Number(((T-2n*L)*A+den-1n)/den+1n);
 const D=potential(h,pick,k);
 const bound=(BigInt(k)*M-BigInt(D)+A-1n)/A;
 if(span(h,bound)<T)throw [h,pick,k,D,bound];
 n++;osc=Math.max(osc,D);
}
if(T!==129501139444362196816778n||n!==15||osc!==1849067)throw [T,n,osc];

```

## Sharper global floor at the 13 gate

Use 13 instead of 19 in the initial dichotomy. If 3 divides H+2 but an odd prime through 13 does not, then j≤11 and the same repair lemma gives 2L+2q(M+E(11)). If all divide H+2, the larger progression through 15015 is still searchable. The 3-nonsynchronized case continues to give a larger bound. At or below the new threshold, the one-prime run screen and primality leave exactly **10,439** heights to check (the loop stops when the bare baseline already reaches the threshold). For each, use the best ordered-run prime first, and then the other primes above 13 through 97. Track all c≤12 directly. For higher c the scaled reduced cost is at least 13A−k, so checking the potential oscillation against this number certifies every omitted higher-cost edge automatically. Across the successful certificates the largest oscillation is 5,820,960. All surgeries on the real prime path are still allowed; neither a periodic route nor a merely local count is being promoted to a full proof. Compare the independent [13-wheel congruence](https://github.com/eliottcassidy2000/math/blob/9eb198f29e12fe1c97a5a00209019d199e4a92eb/research/gilbreath-three-loss-15015-wheel-prime-13-refinement.md), which reaches much higher but only refines the allowed residue of H. The numerical lower floor here includes that exceptional residue.

```js
const L=345744867380n,M=L/2n,q=345744867421n,W0=15015n,A=1000000n;
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
const E=j=>{const R=M/BigInt(j+1);return R+R/2n};
const span=(h,c)=>2n*L+2n*h*c;
const T=span(q,M+E(11));
const Z=new Uint8Array(625000),ps=[];
for(let i=2;i<Z.length;i++)if(!Z[i]){ps.push(i);for(let j=i*i;j<Z.length;j+=i)Z[j]=1;}
function prime(h){const n=Number(h);for(const p of ps){if(p*p>n)return true;if(n%p===0)return false;}throw h;}
function potential(h,p,k) {
 const W=3*p,H=Number(h%BigInt(W)),ok=i=>i%3!==0&&i%p!==0;
 const states=Array.from({length:W},(_,i)=>i).filter(ok),edges=[];
 for(const x of states) {
  const cheap=Array(W).fill(Infinity);
  // Higher costs are checked by the verified oscillation.
  for(let c=1;c<=12;c++) {
   const y=(x+2*(2+H*c))%W;
   if(!ok(y)||cheap[y]<=c)continue;
   for(let t=0;t<=c;t++) if(ok((x+2*(1+H*t))%W)) {cheap[y]=c;break;}
  }
  for(const y of states)if(Number.isFinite(cheap[y]))edges.push([x,y,1000000*cheap[y]-k]);
 }
 const d=Array(W).fill(0);
 for(let i=0;i<states.length;i++) {
  let more=false;
  for(const [x,y,w] of edges)if(d[y]>d[x]+w){d[y]=d[x]+w;more=true;}
  if(!more){
   for(const [x,y,w] of edges)if(d[y]>d[x]+w)throw [x,y,w];
   const D=Math.max(...d)-Math.min(...d); if(D>13000000-k)return null;return D;
  }
 }
 return null;
}
let n=0,osc=0;
for(let h=((q+2n+W0-1n)/W0)*W0-2n;span(h,M)<T;h+=W0) {
 if(h%2n===0n)continue;
 let j=1000,pick=0;
 for(const p of P) {
  let x=Number((h+2n)%BigInt(p));if(!x)continue;
  let r=1;while(x*r%p!==1)r++;
  const jj=Math.max(r-2,p-1-r);if(jj<j){j=jj;pick=p;}
 }
 if(span(h,M+E(j))>=T||!prime(h))continue;
 const den=2n*h*M,k=Number(((T-2n*L)*A+den-1n)/den+1n);
 let D=null;
 for(const p of [pick,...P.filter(p=>p>13&&p!==pick)]){
  if((h+2n)%BigInt(p)===0n)continue;
  D=potential(h,p,k);if(D!==null)break;
 }
 if(D===null)throw [h,pick,k];
 const bound=(BigInt(k)*M-BigInt(D)+A-1n)/A;
 if(span(h,bound)<T)throw [h,pick,k,D,bound];
 n++;osc=Math.max(osc,D);
}
if(T!==134481952500340121146560n||n!==10439||osc!==5820960)throw [T,n,osc];

```
