# Rule 90 holes give the exact mod-16 diagnostic read budget

For the [two-channel adaptive diagnostic reader](https://github.com/eliottcassidy2000/math/blob/ad6a2e4657c8a9018da259815e1c6b1ed7a3c580/research/gilbreath_all_precision_optimal_adaptive_sign_reads_period_three_diagnostics_20261214.md), a comparison in an even-source cone is read at precision 16 iff its signed incoming path sum is nonzero mod 4. At depth N=2^m (comparison rows 0 through N−1), let T=N(N+1)/2 be the number of gates and L=3^m. Over all frozen sign boards the exact extrema are
```
 minimum = L
 maximum = 2T/3 + (9L − 3^(m mod 2))/24.
```
For example at depth 16 the exact interval endpoints are **81 and 121 of 136 signs**. For independent fair signs the mean is (T+L)/2 and the variance is (T−L)/4. Nothing here assumes that actual prime comparisons are independent.

## The complement of Lucas support is the correct carrier

The parity of the signed prefix at (a,j) equals binom(a,j) mod 2. Thus the odd sites are compulsory and number L. Each even site contributes one read iff its signed prefix is 2 mod 4; mark that site by 1 in this case. An even site with two even parents is exactly the XOR of their marks, since signs are invisible on even inputs modulo 4. An even site with two odd parents instead starts a fresh mark. At any given row the odd parents form runs of adjacent odd sites; choosing their signed outgoing residues in {1,3} gives all desired adjacent-sum marks independently along each run. A run with r parents gives r−1 freely chosen marks and has exactly two realizations in its r signs. The odd parent's incoming residue can be arbitrary; it only relabels its own two signs. Thus all new marks are independent coordinates, board by board, and are independent fair bits under independent fair signs, even conditional on earlier rows.

The even complement partitions into the usual inverted triangular holes. Explicitly, for rows a=P+b of a cone of size 2P, lower left/right copies of size P occupy indices 0,…,b and P,…,P+b. The intervening interval b+1,…,P−1 is all even by Lucas. This is the large hole: its first row has two odd parents at every site because the row P−1 was entirely odd. Each later cell of the hole has two even parents within it. Repeat in the three smaller copies. There are exactly 3^(m−1−k) holes of side 2^k−1 for k=1,…,m−1. Each is an independently seedable binary Steinhaus triangle (finite Rule 90 differences). This uses the holes, not the thinned layer banks of the [valuation-preserving bridge theorem](https://github.com/eliottcassidy2000/math/blob/f296ec36acf0632b0cac76e024a5f792f36e8978/research/ramanujan_gilbreath_dyadic_endpoint_compression_all_precisions.md).

## Extremal, exact distribution, and moment consequences

The minimum puts zero in every hole. By [Brunat–Maureso, Theorem 7.9](https://arxiv.org/pdf/1707.06698#page=21) the maximum Steinhaus weight at side n is ceil(n(n+1)/3), also valid by inspection at n=1. It is reached by a prefix of the three-periodic word 110 repeated. At side n=2^k−1 the maximum is 2/3 of the area plus 1/3 if k is odd, otherwise exactly 2/3. Sum over the holes and add the L compulsory reads. There are O=(L−3^(m mod 2))/8 odd-k holes. The resulting upper bound is simultaneously attainable, since all seeds can be chosen simultaneously.

Writing B=(L+1)/2−N for the total number of seed bits, each seed pattern is realized by 2^(T−B) full sign boards: manufacturing the seeds uses the disjoint adjacent comparisons within each odd run, and all remaining choices are free. Thus, if W_n(z) enumerates the weights of Steinhaus triangles by their seed words, the exact sign-board enumerator is
```
   2^(T−B) z^L ∏_(k=1)^(m−1) W_(2^k−1)(z)^(3^(m−1−k)).
```
The minimum occurs on exactly 2^(T−B) sign boards. The same theorem gives three maximal seeds at even k; at odd k≥3 it gives two, and at k=1 only one. This counts maximum boards by multiplying these factors independently and by 2^(T−B). The seed count B equals the number of overlap births (two odd parents and an even child). This is the [sparse lower-chart union-versus-XOR](https://github.com/eliottcassidy2000/math/blob/d47d5701bbe4904ac684638ca5ee17df21dc7f69/research/gilbreath_sparse_rule90_lift_chart_count_20261214.md) bookkeeping at a shared combinatorial operation, not an assertion that its residue-chart cells are these seed sites.

In one hole, every entry is a nonzero linear form in the initial word, and the two extrema of its support are the two endpoints of its defining Pascal interval. No two entries have the same support. Uniform seed words therefore give pairwise independent fair marks within each hole, in addition to the independence between holes. This proves the mean and variance above. In particular the maximum query density tends to 2/3, while the random-board query density tends to 1/2 in probability. It is a count for the **joint diagnostic task** on independent frozen gates, not a bound for arbitrary scalar sign certificates, and the random law is not claimed for prime inputs.

As an actual-sign check, the depth-16 consecutive-prime cone from 3 to 67 takes 108 reads under the synthetic two-channel task (assigning + at ties). The test changes the source outputs being requested; it is not a verification of the leading-prime wall.

## Replay

Construct the attaining sign boards through N=512, exhaust all independent seeds through N=8, and replay the 3-to-67 prime cone.

```js
function build(m,mode){
 const N=2**m,R=Array.from({length:N},()=>new Map());
 function hole(level,a,j){
  if(level<=1)return;
  const P=2**(level-1);for(let i=1;i<P;i++)R[a+P].set(j+i,i-1);
  hole(level-1,a,j);hole(level-1,a+P,j);hole(level-1,a+P,j+P);
 }hole(m,0,0);
 let p=[1],read=0,seeds=0;
 for(let a=0;a<N;a++){
  read+=p.filter(Boolean).length;
  if(a+1>=N)break;
  const b=R[a+1],t=p.slice();
  for(let j=1;j<=a;j++)if((p[j]&p[j-1]&1)!==0){
   if(!b.has(j))throw Error("missing birth");
   const k=b.get(j), want=mode<0?+(k%3!==2):(mode>>seeds)&1;
   t[j]=want?t[j-1]:(4-t[j-1])&3;seeds++;
  }
  p=Array.from({length:a+2},(_,j)=>((t[j]??0)+(t[j-1]??0))&3);
 }
 return {read,seeds};
}
for(let m=1;m<=9;m++){
 const N=2**m,T=N*(N+1)/2,L=3**m,B=(L+1)/2-N,high=2*T/3+(9*L-3**(m%2))/24;
 if(build(m,0).read!==L||build(m,-1).read!==high||build(m,-1).seeds!==B)throw Error("extrema");
 if(m<=3){let z=0,z2=0,hi=0,lo=0;
  for(let x=0;x<2**B;x++){const n=build(m,x).read;z+=n;z2+=n*n;if(n===L)lo++;if(n===high)hi++;}
  const M=z/2**B,V=z2/2**B-M*M;if(M!==(T+L)/2||V!==(T-L)/4||lo!==1||hi!==(m===3?3:1))throw Error("distribution");
 }
 console.log({N,T,min:L,max:high,births:B});
}
const primes=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67];
let y=primes.slice(1).map((x,i)=>(x-primes[i])/2),rows=[];
while(y.length>1){const d=y.slice(1).map((n,i)=>n-y[i]);rows.push(d.map(n=>n<0?-1:1));y=d.map(Math.abs);}
let v=[1],count=0;
for(const sig of rows.reverse()){
 count+=v.filter(Boolean).length;const u=v.map((c,j)=>sig[j]*c);
 v=Array.from({length:v.length+1},(_,j)=>((u[j]??0)+(u[j-1]??0))&3);
}
console.log({primePacketMod16DiagnosticReads:count});
```
