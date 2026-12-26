# Negative marked-germ depth and optimal-inverse-cost atlas: 1275 all-height certificates

26 December 2026. Extends the [explicit negative fresh inverse surcharge and ten-million census](https://github.com/eliottcassidy2000/math/commit/d355ab163abb888c380fd0567d0f33a4014e52c1) from first entry at 5 to **every marked vertex of the three known negative cycles**. A new root-specific product prefix certificate plus a high shell tail gives 1275 least-cost values S_R certified over all possible endpoint heights, not just minima inside the scanned height bank. This includes 414 depths which are whole repeats of their marked negative cycle words. All finite-horizon claims concern these known roots; no classification of possible additional negative cycles is made.

## 1. Full marked entry census, with accumulated valuation

Scan every positive odd u<10^7 under T_-(u)=(3u-1)/2^v2(3u-1), memoizing the first reached cycle **vertex**, number d of odd operations until that entry, and total exponent e. Unlike a cycle-label quotient, first entry at 17 and first entry at 61 are different fresh inverse branches, even though the underlying cycle is identical. Verified all 5,000,000 odd starts without unresolved cases. Counts include the distinguished cycle vertices themselves with depth zero. Independent record residence peak unchanged, 10,180,477,676,467.

|mark v|entry count|max fresh depth|least witness at max depth|
|---:|---:|---:|---:|
|1|1636054|206|6073809|
|5|280521|184|6820833|
|7|1342628|210|8442629|
|17|239307|176|9493145|
|25|274105|207|6228321|
|37|174054|166|9093957|
|55|27918|184|9302849|
|41|15297|122|8344581|
|61|981716|257|6546273|
|91|28400|151|9498465|

Thus the weakest observed lower-geometry entry cutoff in the long negative cycle depends on its mark. For every fresh branch from mark v at depth R exceeding the corresponding maximum, terminal magnitude u>10^7. This is an all-depth conditional height floor for each mark derived from a complete finite starting-height census.

## 2. Sharper product bound from a finite prefix and a universal high tail

For a fresh negative path from mark v to u of length d and total exponent e, its product of correction factors (1-1/(3z_i)) is exactly

    P(v,u)=v*2^e/(u*3^d).

The complete census compares these ratios with **integer cross multiplications**, not floating logs. Let p_v be the minimum product among all endpoints below 10^7, including v itself. Its exact witness is determined by (u,d,e):

|v|u|d|e|p_v approximately|
|---:|---:|---:|---:|---:|
|1|3|1|3|0.888888889|
|5|27|1|4|0.987654321|
|7|9|3|5|0.921810700|
|17|21|3|5|0.959435626|
|25|113433|75|131|0.986361060|
|37|465|16|29|0.992381295|
|55|147|1|3|0.997732426|
|41|219|1|4|0.998477930|
|61|3975|65|109|0.966898024|
|91|243|1|3|0.998628258|

Any longer fresh branch has a last magnitude below 10^7, possibly just its root; that prefix's product is at least p_v. Every later magnitude is >=10^7. The prior exact shell count from [the reciprocal certificate](https://github.com/eliottcassidy2000/math/commit/d355ab163abb888c380fd0567d0f33a4014e52c1) bounds the reciprocal sum of these high states, using b>=24, by 7.0448728716. Since z>=10^7, its log product loss is at most this number divided by 3-10^-7, less than 47/20. And exp(47/20)<11 by e<11/4 and the exact inequality 11^27<4^47. Thus **every** fresh inverse path from v satisfies

    product_i (1-1/(3z_i)) > p_v/11,

including v=1 and terminal paths that leave and return through low heights many times. There is no assumption that the prefix itself stayed below the cutoff: the exact census reads its entire actual trajectory including high excursions. Only the tail after the last small magnitude is uniformly high. This lever gives e.g. p_17/11=544/6237 instead of exp(-28/5).

Numerical tail certificate: the same integer binomial sum from b=24 through512, plus the previously certified tail, gives numerator 70448728716 at denominator 10^10. Its log upper comparison is
    70448728716*10^7*20 < 47*10^10*(3*10^7-1).
All inequality steps are rational.

## 3. Certify an absolute cost minimum with a finite endpoint scan

For each mark v and depth R>=1, let s_R be the least exponent cost found among endpoints in the scan, u_R^bank the first (smallest) endpoint at that cost. For any candidate of cost s<s_R anywhere, the exact product identity gives
    u = v*2^s/(3^R P(v,u)) < 11*v*2^(s_R-1)/(3^R p_v).

If the right hand side is <=10^7, any possible improvement would already lie in the scanned bank. Therefore the witnessed s_R is the exact *all-height* minimum S_R; no out-of-bank endpoint can improve it. Check the inequality by integer cross multiplication of p_v. This does not claim every uncertified row has an out-of-bank improvement; those rows are just not settled by our cutoff. To certify all least-cost endpoints themselves would require the slightly stronger inequality with s_R instead of s_R-1; that is not needed for cost optimality.

|mark|number of all-height certified depths|first consecutive depths 1..|largest certified depth|whole-cycle multiple depths certified|
|---:|---:|---:|---:|---:|
|1|152|150|160|152|
|5|141|140|145|70|
|7|159|157|167|78|
|17|98|93|136|14|
|25|141|132|143|19|
|37|133|104|141|19|
|55|112|84|125|16|
|41|66|63|75|9|
|61|173|160|210|24|
|91|100|83|106|13|
|total|1275|||414|

In particular mark 61 can have a substantially lower actual cost than mark 17 at the same seven-step depth, despite the equal cycle multiplier 3^7/2^11. Below are the exact minimum cost values S_(7k) for k=1..13. All entries marked '-' are intentionally omitted if not certified.

|k|v17|v61|
|---:|---:|---:|
|1|15|12|
|2|30|25|
|3|42|37|
|4|54|47|
|5|65|59|
|6|79|70|
|7|90|83|
|8|102|94|
|9|113|106|
|10|124|119|
|11|136|130|
|12|147|140|
|13|159|155|

The precise certificate is computed from the finite bank and the uniform high-tail product, so upper bounds alone are not used for these rows. At the mark 17, k=15, a certified cost is 183 with witness u=1714961; at the mark 61, k=30, cost347 and u=1144455. The corresponding minimal leading-coefficient extra lengths for sufficiently large positive m on the all-cost-one congruence progression are given by the discussed formula
    h_*(R,E)=floor((S_R-Ek)ln2/ln(3/2))+1.
For example at k=1, mark17 gives h_*=7 while mark61 gives h_*=2; at k=30, mark61 gives h_*=30. This illustrates a real marked cost difference, not a difference in the underlying negative cycle growth multiplier. Equality of nontrivial leading coefficients is impossible by unique factorization of powers of 2 and 3. For sufficiently large k the shorter-than-R competitors are excluded by the fresh-branch premium, and for fixed k sufficiently large m the leading-coefficient test and matching congruence progression are the appropriate comparison. No assertion about every m or about the absolute first meeting anywhere on an orbit is made.

## 4. Explicit fresh-rival surcharge in the period-seven germ

At v=17, use the fresh negative product bound p_v/11 and the positive endpoint identity as in the earlier rail proof. For R=7k, s cost, positive endpoint X=2^s m-u and
    u<=17*2^s(9/26)^(7k),
    X+1 >= [1-17(9/26)^(7k)] (u/17)(p_17/11)3^(7k)m.
Every further inverse odd step shrinks shifted value by at most the factor 2/3. Since
    [1-17(9/26)^7] * 544/(567*11) > (2/3)^7
by literal integers, any smaller fresh rival of odd length 7k+h must satisfy
    h > [ln(3^7/2^11)/ln(3/2)] k + log_(3/2)(u/17) - 7 .
When k>=26, R>176 so u>10^7 by the marked census and therefore h > .16195483459... k + 25.76455... . This stronger explicit lower bound is independent of the positive parameter m. For the length-two mark5, the corresponding p_5/11 and factor 1-5(9/26)^(2k) exceed (2/3)^6 once k>=3; thus
    h > .29048870865... k + log_(3/2)(u/5) - 6
and for k>=93, u>10^7 supplies a positive surcharge of more than 29.7. These comparisons require truly fresh last odd predecessors. Any extension to first full-step meetings needs to retain halving-chain aliases separately.

## 5. Exact replay

Below is the integer census and cross-multiplication certificate (JS, same recurrence used for the earlier executed scan, now retaining both named root and cost). No cached external corpus is needed. The Markov-tail constant from section 2 is the exact rational verification in the preceding product note with the lower dyadic limit changed from 4 to 24. The tables follow from the same run; depths omitted from the finite bank are not filled by interpolation.

```js
const M=10000000,L=12000000,D=new Int32Array((L+1)>>1),E=new Int32Array(D.length),root=new Uint8Array(D.length);
const marks=[1,5,7,17,25,37,55,41,61,91],succ=[1,7,5,25,37,55,41,61,91,17],p2=[1n],p3=[1n];
function pow(a,p,i){while(p.length<=i)p.push(p.at(-1)*a);return p[i]}
for(let i=0;i<marks.length;i++){let x=3n*BigInt(marks[i])-1n;while(!(x&1n))x>>=1n;if(x!==BigInt(succ[i]))throw Error("cycle");root[marks[i]>>1]=i+1}
let counts=Array(10).fill(0),max=Array(10).fill(0),arg=Array(10).fill(0),mins=Array.from({length:10},()=>[]),best=marks.map(v=>({u:v,d:0,e:0,p:1n,q:BigInt(v)})),peak=0n;
for(let a=1;a<=M;a+=2){
 let x=BigInt(a),path=[],cost=[],seen=new Set();
 while(x>=BigInt(L)||!root[Number(x)>>1]){
  if(seen.has(x)||path.length>=10000)throw Error("unresolved");
  seen.add(x);path.push(x);if(x>peak)peak=x;
  let e=0;x=3n*x-1n;while(!(x&1n)){x>>=1n;e++}cost.push(e);
 }
 let i=Number(x)>>1,r=root[i],d=D[i],s=E[i];
 for(let j=path.length-1;j>=0;j--){d++;s+=cost[j];let y=path[j];if(y<BigInt(L)){let k=Number(y)>>1;root[k]=r;D[k]=d;E[k]=s}}
 let j=a>>1,r0=root[j]-1,d0=D[j],s0=E[j];counts[r0]++;
 if(d0>max[r0]){max[r0]=d0;arg[r0]=a}
 if(d0>0&&(!mins[r0][d0]||s0<mins[r0][d0].s))mins[r0][d0]={u:a,s:s0};
 const p=pow(2n,p2,s0),q=pow(3n,p3,d0)*BigInt(a),b=best[r0];
 if(p*b.q<b.p*q)best[r0]={u:a,d:d0,e:s0,p,q};
}
if(String(counts)!=="1636054,280521,1342628,239307,274105,174054,27918,15297,981716,28400")throw Error("entry");
if(String(max)!=="206,184,210,176,207,166,184,122,257,151")throw Error("depth");
let total=0,whole=0;
for(let i=0;i<marks.length;i++){
 let v=BigInt(marks[i]),b=best[i],num=v*b.p,den=b.q,cert=[];
 let period=i===0?1:i<3?2:7,E0=i===0?1:i<3?3:11;
 for(let R=1;R<mins[i].length;R++)if(mins[i][R]){
  let c=mins[i][R];
  if(11n*v*pow(2n,p2,c.s-1)*den<=BigInt(M)*pow(3n,p3,R)*num){
   cert.push(R);total++;
   if(R%period===0){whole++;let k=R/period,d=c.s-E0*k,h=0;while(pow(3n,p3,h)<=pow(2n,p2,h+d))h++;
    console.log(marks[i],k,R,c.u,c.s,h);}
  }
 }
 console.log(marks[i],cert.length,Math.max(...cert));
}
if(total!==1275||whole!==414)throw Error("cost");
```

Archive interpretation: the [marked inverse cost finite policy](https://github.com/eliottcassidy2000/each-problem/commit/619dad6fa7395d1a8228da878e960bd70d95f3e2) gives an upper construction from unit residues; the new certificates give actual absolute cost minima on a substantial set of depth values by bounding all excluded heights. The [negative germ shell count](https://github.com/eliottcassidy2000/each-problem/commit/6445af9c096aed45ab2efec55648abf5eefcadb7) provides the high-only remainder; keeping the last-low prefix product resembles the [stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1) rather than assigning the wrong common root. The genuinely unbounded marked minimum-cost problem remains open.
