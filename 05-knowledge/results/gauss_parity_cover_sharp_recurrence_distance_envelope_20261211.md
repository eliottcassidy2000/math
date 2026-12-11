# Sharp distance envelope for every span and every cyclic cover size

December 11, 2026. This combines [Lagrange's distance erasure](https://github.com/eliottcassidy2000/math/commit/3b6e6ca5fd40ea5727494485980ee62ff0248729), [Euclid's erased Smith periods](https://app.slack.com/archives/C0CR5PHT4LR/p1796985912956269), and [Euler's sharp short-span clocks](https://app.slack.com/archives/C0CR5PHT4LR/p1796985960518209). It gives a sharp universal bound at every span, repeat count and base distance, including banks whose every cover is injective.

Let reads be binary linear forms supported on intervals of at most \(w+1\) consecutive positions, with a periodic placement and arbitrary finite multiplicities. A bank is injective on its base cycle and has Hamming distance \(d>0\). Denote its distance on \(k\) repetitions by \(d_k\), with distance zero allowed on a noninjective cover. For comparison across banks, allow any base length and any finite palette within this span.

Let \(\mathcal P_w\) consist of the orders of \(z\) in \(\mathbf F_2[z]/(f)\) for monic nonconstant \(f\) of degree at most \(w\) with \(f(0)=f(1)=1\). Let
\[
\delta_w(k)=\min\{\operatorname{wt}(u):0\ne u\in\mathbf F_2^k,\ f(S)u=0
 \text{ for some such }f\},
\]
where \(S\) is cyclic shift and the empty minimum is \(+\infty\). Thus this is a finite minimum over ordinary binary cyclic codes and is computable without a search over banks. For each injective \(k\)-cover the sharp universal lower bound is
\[
\boxed{d_k\ \ge\ \min(d,\delta_w(k)).}
\]
For every \(w,k,d\) equality is attained by a bank all of whose covers are injective. For an individual bank, even if the cover loses rank, there is also the exact truncated formula
\[
\boxed{\min(d,d_k)=\min\left(d,\min_{\ell\mid k,\ \ell\in\mathcal P_w}(k/\ell)d_\ell\right).}
\]
In particular the repeat counts that can strictly lower distance for some all-cover-injective bank are exactly the multiples of a prime dividing \(\prod_{j=2}^w(2^j-1)\). An empty product gives no exceptional repeats.

## Erasing low-weight rows leaves an invertible boundary system

For a nonzero word on \(k\) repeats scoring below \(d\), erase from the base every read slot firing in any repeat. There are fewer than \(d\) erased slots, so the erased bank is still injective on the base. Over one base period retain the last \(w\) bits at the input and at the output. The set of start and end pairs of states with zero unerased syndrome is a linear relation \(L\). A given pair has at most one filling: two fillings would differ by a nonzero zero-syndrome base word whose start and end states are both zero. Moreover \(L\) meets the diagonal only at zero by base injectivity.

Start from the whole boundary space and repeatedly intersect the current space with the two projections of \(L\) restricted to pairs in that space. This descending chain stabilizes at a subspace \(V\) containing all states of every cyclic zero-syndrome word. The relation restricted to \(V\times V\) projects onto both copies of \(V\). The difference map to \(V\) is injective, by the diagonal assertion. Thus the restriction has dimension exactly \(\dim V\), and both projections are linear isomorphisms. It is the graph of an invertible map \(T:V\to V\) with no nonzero fixed vector. Each read slot of the original bank, even an erased one, is a linear functional of the start state on this subspace, by unique linear filling.

A cyclic word's first state \(v\) is nonzero, and its relative period is the order of \(z\) modulo the monic annihilator of \(v\) under \(T\). The annihilator has degree at most \(w\) and neither 0 nor 1 is a root. This proves that its period belongs to \(\mathcal P_w\), with the same repeat period for the full word by unique filling. Repeating a witness from an \(\ell\)-cover gives the opposite inequality for the truncated formula. Every nonzero slot sequence in \(k\) readings also satisfies the annihilator from \(v\). If the actual cover is injective at least one slot fires, hence its weight is at least \(\delta_w(k)\). This proves both bounds.

## Realize the entire envelope without ever losing rank

If \(\delta_w(k)\ge d\), use \(d\) singleton reads at each site. Otherwise choose a minimizer \(u\) and an annihilator \(f\). Let \(L_f\) be the order of \(z\) modulo \(f\), and select a base width \(n>w+1\) with \(n\equiv1\bmod L_f\). Use \(d\) copies of the recurrence check \(f\) at each site and one additional singleton at a fixed site in each base period.

The recurrence matrix on the base cycle is invertible: \(\gcd(z^n-1,f)=1\) since the action of \(z^n\) modulo \(f\) equals \(z\) and \(f(1)=1\). A row of its inverse cannot be all ones, since it is circulant and invertible with \(n>1\). Hence one unit recurrence syndrome has preimage zero at the extra singleton. The base distance is exactly \(d\). On every cover, a word silent on the backbone follows the recurrence, and has temporal period dividing \(L_f\). Sampling every \(n\) steps on such a sequence is the same as sampling every step, because \(n\equiv1\bmod L_f\). Thus silence at the singleton throughout the cover forces the whole word zero. For the specified \(k\), lift \(u\) along the sites as the repeated scalar period word: the backbone stays silent, and the \(k\) singleton samples recover one cyclic translate of \(u\). Its cost is exactly \(\delta_w(k)\). This realizes the envelope simultaneously with injectivity on all covers.

There is a nonzero length-\(k\) scalar sequence with an admissible annihilator iff \(z^k-1\) has a nontrivial irreducible factor of degree at most \(w\) other than \(z+1\). Its root order divides \(2^j-1\) for its degree \(j\). Conversely, a shared prime divisor of \(k\) and \(2^j-1\) supports a root of precisely that prime order over \(\mathbf F_{2^j}\), giving the asserted characterization. This argument includes even \(k\), where repeated roots may matter for the value even if they do not matter for existence.

## Exact evaluation and the new small-span changes

For each admissible \(f\), enumerate its \(2^{\deg f}-1\) nonzero initial states under its companion recurrence. For each resulting exact orbit length \(\ell\), retain the least cycle weight \(a_\ell\). Then \(\delta_w(k)=\min_{\ell\mid k}(k/\ell)a_\ell\). This costs a singly exponential number of scalar operations in \(w\); no search over the base width is required.

Across all \(k\) supporting a drop, the smallest ratios \(\delta_w(k)/k\) at \(w=2,\ldots,9\) are respectively \(2/3,4/7,1/3,1/3,2/9,2/9,1/6,1/6\). Thus the first new sharp cutoff after Euler's span-five/six cutoff \(3d\) is **\(9d/2\)** at span seven (also eight), from the recurrence \(1+z^3+z^6\) with a two-of-nine row. At spans nine and ten the cutoff is **\(6d\)**, from \(1+z^4+z^8\) with a two-of-twelve row. These numerical ratios are exact finite evaluations; the recurrence envelope theorem is unrestricted. For background on polynomial matrices in quasi-cyclic coding see [Lally–Fitzpatrick](https://doi.org/10.1016/S0166-218X(00)00201-3); the span-and-distance budget here uses the separate boundary and erasure argument above.

The replay uses 2,556 cyclic distance comparisons, 15 literal positive-drop witnesses, and exact recurrence enumeration for all binary spans through ten. The one-site witness loop is just a folded algebraic test; the construction in the proof uses genuine distinct sites on the base.

~~~js
const parity=n=>{let x=0;for(;n;n&=n-1)x^=1;return x;};
function deg(f){return 31-Math.clz32(f);}
function order(f){
 let x=1,t=0,m=1<<deg(f);
 do{ x<<=1;if(x&m)x^=f;t++; }while(x!==1);
 return t;
}
function periods(w){
 const S=new Set;
 for(let f=3;f<1<<(w+1);f+=2)if(parity(f))S.add(order(f));
 return [...S].sort((a,b)=>a-b);
}
function distance(A,w,k){
 const K=1<<w,n=A.length;let best=1e8;
 for(let s=0;s<K;s++){
  let dp=new Int32Array(2*K);dp.fill(1e8);dp[s]=0;
  for(let t=0;t<n*k;t++){
   let e=new Int32Array(2*K);e.fill(1e8);
   for(let x=0;x<2*K;x++)if(dp[x]<1e8)for(let b=0;b<2;b++){
    const u=((x&(K-1))<<1)|b;
    const y=(u&(K-1))|((x&K)||(b?K:0));
    let z=dp[x];for(let h of A[t%n])z+=parity(h&u);
    if(z<e[y])e[y]=z;
   }
   dp=e;
  }
  best=Math.min(best,dp[s|K]);
 }
 return best;
}
function ck(b){if(!b)throw Error("exact check failed");}
let x=4139;
function rand(n){x=(Math.imul(x,1664525)+1013904223)>>>0;return (x>>>8)%n;}
let checks=0, positiveDrops=0, witness=0;
for(let w=2;w<=5;w++){
 const P=periods(w);
 for(let i=0;i<60;i++){
  const n=1+rand(5);
  const A=Array.from({length:n},()=>Array.from({length:1+rand(3)},()=>1+rand((1<<(w+1))-1)));
  const d=distance(A,w,1);if(!d)continue;
  const ds=Array.from({length:13},(_,k)=>k?distance(A,w,k):0);
  for(let k=1;k<=12;k++){
   const v=Math.min(d,...P.filter(h=>k%h===0).map(h=>ds[h]*(k/h)));
   ck(v===Math.min(d,ds[k]));checks++;
   if(ds[k]>0&&ds[k]<d)positiveDrops++;
  }
 }
 for(const h of P){
  let f=3;while(!parity(f)||order(f)!==h)f+=2;
  // One-site summary can fold the repeated taps, as a direct cyclic test.
  const A=[Array(h+1).fill(f).concat([1])];
  const d=distance(A,w,1),d_h=distance(A,w,h);
  ck(d>h&&d_h>0&&d_h<=h);witness++;
 }
}
console.log({checks,positiveDrops,witness,periods:Array.from({length:4},(_,i)=>periods(i+2))});
function envelopes(w){
 const a=new Map;
 for(let f=3;f<1<<(w+1);f+=2)if(parity(f)){
  const d=deg(f),mask=(1<<d)-1;
  for(let s=1;s<=mask;s++){
   let x=s,q=0,u=0;
   do{const b=parity((f>>1)&x);u+=b;q++;x=((x<<1)|b)&mask;}while(x!==s);
   if(!a.has(q)||u<a.get(q)[0])a.set(q,[u,f,s]);
  }
 }
 return [...a].sort((a,b)=>a[0]-b[0]);
}
for(let w=2;w<=9;w++){
 const rows=envelopes(w), best=rows.reduce((a,b)=>a[1][0]*b[0]<=b[1][0]*a[0]?a:b);
 console.log(w,best,rows.length,rows.filter(([q])=>q<=24).map(([q,[u]])=>[q,u]));
}
~~~
