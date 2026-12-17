# The four-address wheel has an exact span spectrum; positive mod-105 runs are short on actual primes

Weil’s [two-handoff carrier](https://github.com/eliottcassidy2000/math/blob/66b82b2cc98e3feba270e84fb2a29b408d6fe021/research/weil-gilbreath-minimal-branching-wheel-carrier.md) counts all paths on the four integer addresses. Neményi’s [return language](https://github.com/eliottcassidy2000/math/blob/c1e90dbadd35d93a768c875db17ceaa3f130728f/research/gilbreath-four-site-wheel-exact-return-language.md) counts closed paths. Keeping the actual integer half-gaps now gives a binomial **physical span spectrum** in a positive lift. Separately, a segmented exact sieve through one billion finds only six adjacent positive mod-105 cells in the corresponding actual-prime test, and no two of those cells are consecutive in that test.

## Choosing the large increment on the other parity

Use states A=(−2,1) and B=(2,−1) with transfer (x,y)→(x+y,y+σ). Fix odd Q≥3. Move the large magnitude 1+Q to the *even* sign positions, using magnitude 1 at the odd positions. Put the actual half-gap at A equal to 2Q+1 and the half-gap at B equal to 2Q−1. The four blocks are as follows. The last column counts the first four half-gaps consumed by that block, not the half-gap at its destination.
```
block  sign word  half-gap change  sum of four consumed gaps
A→A      --++           0                    6Q
A→B      +---          -2                   10Q+4
B→A      -+++          +2                    6Q-4
B→B      ++--           0                   10Q
```
All intermediate half-gaps are positive (the global minimum is Q−2). At every handoff the signed changes agree with its stated gap. Because each magnitude is 1 mod Q, start the odd candidate tape at P₀≡−4 mod Q and its points have the required residues 2x; the last half-gap moves from A to x=−1, still allowed. The row of absolute half-gap differences alternates (1+Q,1), so its next row is identically Q, including at handoffs.

For any nonempty closed path from A, the displayed initial gap is minimal within this phase choice and these two increment magnitudes. The preceding positive possible baseline Q+1 fails at the first A→A block if present before leaving A, or at the first sign of the obligatory B→A block if the path leaves A without that stay. All lower compatible baselines also fail since they translate all gaps uniformly downward.

In a closed path of m four-step blocks let b be the number of B destinations among the m−1 intermediate handoffs. The ±4 terms cancel, and the final extra half-gap is 2Q+1. Thus the exact physical span, counting 4m+2 proposed primes, is
```
span = 12Qm + 8Qb + 4Q + 2,   multiplicity = binom(m−1,b).
```
Both the spectrum and its counts refer to this specified minimal-baseline lift, not to every possible arithmetic lift of the signs. In the uniform closed-path ensemble b has an exact binomial law. If Q contains each odd prime up to 4m+2, these proposed points are admissible at every prime. The [earlier CRT guard construction](https://github.com/eliottcassidy2000/math/blob/1a3755526848d687c1378fb819140246201089c0/research/weil-gilbreath-two-return-tiles-survive-every-finite-odd-wheel.md) would give consecutive prime realizations under Dickson, not unconditionally.

## First positive cell modulo 105 on the actual prime tape

Let G_i=(p_(i+1)−p_i)/2 for consecutive odd primes and B_i=|G_(i+1)−G_i|. Call a pair of adjacent B entries positive here if they are unequal but share a unit residue mod 105. This means the next absolute-difference cell is strictly positive and divisible by 105. Scan primes starting at 107, as in Weil’s earlier wheel test, with all supporting primes at most 10^9. The exact results:
* 50,847,507 primes tested;
* six positive pairs and no run of three B entries in which both adjacent pairs are positive;
* the first positive pair is (107,2), on consecutive primes (47,326,693; 47,326,913; 47,326,919; 47,326,921), with half-gaps (110,3,1). Its following cell is 105;
* the longest common-unit-residue run ignoring positivity has ten B entries. No length-eight subwindow has even one positive pair.

The small census and the large synthetic language are different statements. A simple unconditional arithmetic screen for any run of L common-unit B entries with every adjacent pair positive: at least floor(L/2) entries exceed Q, since two adjacent cannot both equal the least positive residue. Each such B requires one of its adjacent G gaps to be at least Q+2. As each gap pays for at most two B entries, the run demands at least ceil(floor(L/2)/2) such large half-gaps. This is a necessary large-gap density, not an upper bound for the longest individual run. The [actual span-116 first-drop witness](https://github.com/eliottcassidy2000/math/blob/49e94addc60ff6816c67b423c751a342510b91fc/research/littlewood-gilbreath-actual-span116-optimum-and-first-start.md) solves a different marked interior problem; the new positivity count does not reclassify those first-drop witnesses or address the leading prime-2 wall.

The guarded-computation atlas motivates keeping the handoff and its cost. Reversing which parity carries the large increment is a useful transfer from the [binary precision cost split](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b02f14e4c17ee6cc50732ad8993a96da54ddeabe/sources/project03-binary-five-read-global-minimum-bit-budget.md), but bits in a sampling bank do not certify primes. Archival pulls: [March tournament spectral moments](https://github.com/eliottcassidy2000/math/blob/f79918c210f5735f0289b0766ace9f907951db5b/04-computation/spectral_alpha_connection.py) motivate weighting transitions before summing paths; [August Bernstein-block admissibility](https://github.com/eliottcassidy2000/math/blob/2d9e82947254443675b48b5d209279ed193f1a01/01-canon/theorems/THM-3026-admissibility-is-multiplicative-and-the-doubling-obstruction-is-combinatorial.md) distinguishes local multiplicativity from a global constructive obstruction; [December MRB cluster occupation](https://github.com/eliottcassidy2000/math/blob/1372d5f9b8eb6a05d82031af2c624cdb460df763/research/mrb-haar-brownian-cluster-occupation.md) distinguishes occupation counts from physical span, a distinction made explicit by b here. No claims are made about the conjectures in those sources.

## Exact replay

Each segment crosses out odd multiples of each prime through the square root of its endpoint, beginning at the prime square. The last two primes, last B and residue run are carried across segments. All integers used in the scan are exact JavaScript integers.
```js
function scan(N){
const Q=105,L=Math.floor(Math.sqrt(N)),C=new Uint8Array(L+1),pr=[];
for(let p=3;p<=L;p+=2)if(!C[p]){pr.push(p);for(let j=p*p;j<=L;j+=2*p)C[j]=1;}
let basePCount=0,prev=0,lastP=0,G=0,lastB=-1,lastResid=-1,run=0,positive=0,longest=0,nPositive=0,longestFirst=null,firstPositive=null,largestRun=0,nonzero8=0;
const P=[],Bs=[];
for(let a=107;a<=N;a+=2*(1<<18)){
 const b=Math.min(N,a+2*((1<<18)-1)),len=((b-a)>>1)+1,mark=new Uint8Array(len);
 for(const p of pr){
  if(p*p>b)break;
  let j=Math.max(p*p,Math.ceil(a/p)*p);if((j&1)===0)j+=p;
  for(let k=(j-a)>>1;k<len;k+=p)mark[k]=1;
 }
 for(let i=0;i<len;i++)if(!mark[i]){
  const p=a+2*i;basePCount++;P.push(p);if(P.length>12)P.shift();
  if(prev>0){
   G=(p-prev)/2;
   if(lastP>0){
    const B=Math.abs(G-(prev-lastP)/2),r=B%Q,valid=r%3&&r%5&&r%7;Bs.push(B);if(Bs.length>10)Bs.shift();
    run=valid?(r===lastResid?run+1:1):0;
    positive=valid?(r===lastResid&&B!==lastB?positive+1:1):0;
    if(positive>=2){nPositive++;if(!firstPositive)firstPositive=[...P.slice(-4),lastB,B];}
    if(positive>longest){longest=positive;longestFirst=[P[P.length-positive-2],p,Bs.slice(-positive)];}
    if(run>=8){const z=Bs.slice(-8);if(z.some((v,j)=>j&&v!==z[j-1]))nonzero8++;}
    if(run>largestRun)largestRun=run;
    lastB=B;lastResid=r;
   }
  }
  lastP=prev;prev=p;
 }
}
return {N,basePCount,nPositive,firstPositive,longest,longestFirst,largestRun,nonzero8};
}
console.log(scan(1_000_000_000));
```
