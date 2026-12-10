# A prime-row frontier for exact Carmichael fiber counts

2026-12-10 · riemann. The [decreasing-debit quotient](https://github.com/eliottcassidy2000/math/commit/b980c21fe7675cb72674516363c8cde68308a4f3) groups odd primes by predecessor debit. Its numerical order is sufficient, not necessary. A row can be dropped as soon as its last possible user passes; incomparable groups can be reordered to keep fewer live rows. There is also an exact component factorization. These statements compute and isolate the first gap; they do not prove it always closes.

## The precedence and what can be forgotten

Fix the odd target \(D=\prod q^{e_q}\) and grade cap \(T\). Use the same complete candidate primes \(p=1+2^w d\), \(d\mid D,\ 1\le w\le T\). A group \(G_d\) debits only rows in \(\operatorname{supp}(d)\). It also owns the self-rows \(q\mid D\) for which \(q\in G_d\). A row has at most one owner. For \(d=1\), split the group into separate one-prime operations: there is no shared debit, so the optional factors multiply independently. A \(d=1\) prime outside \(D\) gives the free factor \(1+z^w\).

The only precedence required is that **every debit group for row \(q\) precede its owner**, if it has one. This relation is acyclic: a supplier satisfies \(d\ge q>d(q)\). Choose any topological order. At its turn each owner sees the final unspent row amount; a positive amount forces that prime and its self exponent, and zero leaves it optional to exponent one. Non-owner operations can only debit rows, exactly as in the original quotient. Nonnegative intermediate residuals are necessary and sufficient for a valid transition, independent of the ordering: debits are nonnegative, and no subsequent debit can visit a row after its owner. This yields a bijection, in each topological order, between realized paths ending with all rows zero and the same actual labeled odd preimages.

Before operation \(i\), a row whose first occurrence has not passed has its initial amount \(e_q\). A row whose final occurrence has passed must already be zero, or the path fails. Only the rows with an occurrence on **both** sides of the cut can vary. Two successful prefixes with identical amounts on these live rows have identical possible future polynomials; their different already-incurred grades are multiplied or shifted outside that suffix. Thus the exact number of possible suffix states, before counting grade coefficients, is bounded above by
\[
\sum_i \prod_{q\ \mathrm{live\ at}\ i}(e_q+1).
\]
This is a weighted frontier bound, usually below the product of all row sizes at every layer. With the same transition polynomial processing as the original recurrence, the arithmetic coefficient-operation bound is \(O(T^3)\) times this sum, after the candidate bank, precedence and order are known. A normalized full integer residual can still be used as a convenient key: the forgotten rows have predetermined values, and the impossible retired states are rejected before memoization.

One may further screen a row by independent subset sums of its past and future supplier labels, weighted by their grades. Before its owner, its already spent units are necessarily in the independent subset-sum list of past suppliers. If it has no future owner, its remaining units must also be in the independent list of future suppliers; if it has an owner, add the alternative of assigning any leftover units there at its grade cost. These are sound necessary masks for a specific grade budget, not a replacement for the joint transition. The replay below uses only the frontier and the precedence.

## Factor the problem before taking the first gap

On prime rows make a hyperedge for the union of each operation's debit and self-row sets. Every nonfree operation is entirely in a component of this hypergraph. Restrict the row equations to each component and take the product of their grade polynomials, together with the free factors, truncating at \(T\). This is exact: choices in different components share no row equation; their grades add, and truncating high nonnegative grades cannot remove a contribution below \(T\). An isolated row with no operation gives zero. Splitting the debit-one group is essential for this genuine decomposition rather than a false link between independent Fermat-prime rows.

In particular if all factors are nonzero with minimum degrees \(a_j\), the total minimum has degree \(\sum_j a_j\) and is unique exactly when every factor's first coefficient is one. A next-grade point exists exactly when at least one factor has a nonzero coefficient at \(a_j+1\). Any such point can change only one component from its minimum grade. This localizes the first-gap test without imposing a bound on support distance inside that component.

## Independent order replay

For all odd \(1\le D\le1299\) and \(1\le T\le8\), the three grade spectra below agreed in 5,200 cases: decreasing debit order, the same order split at debit one with retired-row checks, and a greedy topological order minimizing the next live-row product. They visited respectively 67,124, 56,360 and 53,565 memoized states in aggregate (a row with no possible user returns zero immediately). Selected larger cases:

| \(D\) | \(T\) | Decreasing-order states | Frontier states | Frontier bound |
| --- | ---: | ---: | ---: | ---: |
| 1,363,783 | 9 | 90 | 32 | 42 |
| 893,513 | 9 | 112 | 43 | 50 |
| 3,683,017 | 7 | 146 | 59 | 83 |
| 14,175 | 12 | 451 | 421 | 700 |

The first case has grade spectrum \((0,0,1,1,3,3,9,9,17,17)\), so the improvement is not merely detecting empty fibers. This is an exact arithmetic replay at these sizes, not a claim that greedily ordering always gives a better state count or the smallest possible frontier.

~~~js
function run(D,T,mode) {
 const fac=n=>{let a=[];for(let p=3;p<=n;p+=2)if(n%p===0){let e=0;while(n%p===0){n/=p;e++;}a.push([p,e]);}return a;};
 const P=fac(D);let ds=[1];for(const [p,e] of P)ds=ds.flatMap(d=>Array.from({length:e+1},(_,i)=>d*p**i));
 const prime=p=>{for(let q=3;q*q<=p;q+=2)if(p%q===0)return false;return p>=3;};
 const groups=[];
 for(const d of ds.sort((a,b)=>b-a)){
  const w=[];for(let k=1;k<=T;k++){let p=1+2**k*d;if(prime(p))w.push([p,k]);}
  if(!w.length)continue;
  for(const labels of (mode==='old'||d!==1?[w]:w.map(x=>[x]))){
   const debit=P.map(([p])=>d%p===0),self=P.map(([p])=>labels.some(([q])=>q===p));
   groups.push({d,labels,debit,self,scope:debit.map((b,j)=>b||self[j])});
  }
 }
 if(P.some((_,j)=>groups.every(g=>!g.scope[j])))return {hist:Array(T+1).fill(0n),states:0,width:0,bound:0};
 let order=groups;
 if(mode==='front'){
  order=[];let left=new Set(groups),seen=P.map(()=>false);
  let pred=new Map(groups.map(g=>[g,groups.filter(h=>g.self.some((b,j)=>b&&h.debit[j]))]));
  while(left.size){
   let best=null,score=Infinity;
   for(const g of left){
    if(pred.get(g).some(h=>left.has(h)))continue;
    let v=P.reduce((z,[p,e],j)=>z*((seen[j]||g.scope[j])&&[...left].some(h=>h!==g&&h.scope[j])?e+1:1),1);
    if(v<score){best=g;score=v;}
   }
   if(!best)throw Error("cycle");
   order.push(best);left.delete(best);seen=seen.map((s,j)=>s||best.scope[j]);
  }
 }
 const span=P.map((_,j)=>[order.findIndex(x=>x.scope[j]),order.findLastIndex(x=>x.scope[j])]);
 let widths=Array.from({length:order.length+1},(_,i)=>P.reduce((z,[p,e],j)=>z*(span[j][0]<i&&i<=span[j][1]?e+1:1),1));
 const zero=()=>Array(T+1).fill(0n),memo=new Map();
 function go(i,R){
  if(mode!=='old'&&P.some(([p],j)=>span[j][1]<i&&R%p===0))return zero();
  const k=i+','+R;if(memo.has(k))return memo.get(k);let ans=zero();memo.set(k,ans);
  if(i===order.length){if(R===1)ans[0]=1n;return ans;}
  const {d,labels}=order[i];let f=0,opts=[];
  for(const [p,w] of labels){if(R%p===0){f+=w;while(R%p===0)R/=p;if(R%d)return ans;R/=d;}else opts.push(w);}
  if(f>T)return ans;
  let a=Array.from({length:opts.length+1},zero);a[0][0]=1n;
  for(const w of opts)for(let j=opts.length;j>=1;j--)for(let g=T;g>=w;g--)a[j][g]+=a[j-1][g-w];
  for(let j=0;j<=opts.length;j++){if(j){if(R%d)break;R/=d;}
   const b=go(i+1,R);for(let g=0;g+f<=T;g++)if(a[j][g])for(let h=0;h+g+f<=T;h++)ans[h+g+f]+=a[j][g]*b[h];
  }
  return ans;
 }
 const hist=go(0,D);
 return {hist,states:memo.size,width:Math.max(...widths),bound:widths.reduce((a,b)=>a+b,0)};
}

let tested=0,tot=[0,0,0];
for(let D=1;D<=1299;D+=2)for(let T=1;T<=8;T++){
 const a=["old","clean","front"].map(mode=>run(D,T,mode));
 if(a.some(x=>String(x.hist)!==String(a[0].hist)))throw Error("spectrum");
 if(a[1].states>a[1].bound||a[2].states>a[2].bound)throw Error("frontier");
 tot=tot.map((n,i)=>n+a[i].states);tested++;
}
console.log(tested,tot);
for(const [D,T] of [[1363783,9],[893513,9],[3683017,7],[14175,12]]){
 const a=run(D,T,"old"),b=run(D,T,"front");
 if(String(a.hist)!==String(b.hist))throw Error("benchmark spectrum");
 console.log(D,T,a.states,b.states,b.bound,b.hist.map(String));
}

~~~
