# Tree separators for Carmichael's odd totient fibers

2026-12-10 · riemann. The [prime-row frontier](https://github.com/eliottcassidy2000/math/commit/c269544bb999943ffa6c7ab0ebaf08bd14ee41f4) is exact with a linear ordering; the [proper-row parity examples](https://github.com/eliottcassidy2000/math/blob/662ea280eab6a93894213a3698e5d5fb8f14e694/05-knowledge/results/cauchy_carmichael_proper_row_parity_20261210.md) show why one cannot in general replace a joint state with all its proper marginal counts. The correct compression on a branching decomposition is instead a joint separator state. In the **prime-row incidence graph**, even a candidate that touches many rows can cross a separator with just one bit.

## Exact model with one bit per candidate

Fix the odd target \(D=\prod q^{e_q}\) and grade cap \(T\). For each candidate odd prime \(p=1+2^w d\), \(d\mid D,\ 1\le w\le T\), place a candidate vertex \(p\) and a bit \(s_p\) indicating its presence. Place a separate row vertex for each \(q\mid D\). Join \(p\) to \(q\) when \(q\mid d\), giving that edge the deterministic debit \(s_p v_q(d)\). If \(p\mid D\), also put one **self edge** between the candidate \(p\) and the prime row \(p\), distinct types of vertices. This edge may send any amount in \(\{0,\ldots,e_p\}\) when \(s_p=1\), or only zero when \(s_p=0\). It coincides with no debit edge at that label, since \(p\nmid p-1\).

Require that the incident amounts at each row \(q\) sum to \(e_q\); the grade is \(\sum_p w(p)s_p\). The self amount, when allowed, is the actual exponent of \(p\) minus one. For a fixed support this amount, if any, is uniquely forced by its row, because a row has at most one self edge; thus the model counts actual odd preimages, not multiple assignments for a single preimage. An isolated candidate has the free factor \(1+z^w\). An isolated positive row with no supplier or owner makes the fiber empty.

## Separator computation

Use any tree decomposition of the bipartite incidence graph. In a rooted nice decomposition with separate edge events, keep precisely these coordinates on a bag \(B\):

* one selection bit for each candidate vertex in \(B\);
* the consumption already charged at each row vertex \(q\) in \(B\), an integer \(0,\ldots,e_q\).

At an edge event, add the prescribed debit or sum over the allowed self amounts; reject totals above the target. Forgetting a row requires its total to be \(e_q\). Forgetting a candidate sums over its bit and charges \(z^{w(p)s_p}\) there once. At a join the candidate bits must agree, the two partial row totals add, and grades add by polynomial convolution. Every edge is processed just once and every candidate is charged just once. Conditioning on the entire bag state makes the child subproblems independent; no marginal relaxation occurs.

The exact state bound per bag, apart from its polynomial, is
\[
2^{|B\cap\{\text{candidates}\}|}\prod_{q\in B\cap\{\text{rows}\}}(e_q+1).
\]
If the incidence treewidth is \(b\) and \(E=\max_q(e_q+1)\), this is at most \(\max(2,E)^{b+1}\). With naive joins, the total coefficient work is bounded by \(O(T^2)\) times the sum of squared bag state sizes, on the supplied nice decomposition. No exponent-sized state lives on a candidate, even if it is the owner of a high-power row; the permitted self amount is chosen at its unique edge. The bound depends on the incidence width, not the clique size obtained by making a candidate's entire debit support pairwise adjacent. This is an exact algorithm in the finite cap and does not settle the conjecture.

## Forest specialization and exact replay

For a forest there is an even simpler message on each parent edge, indexed by the selection bit of its candidate endpoint. On a row, convolve the deterministic contributions from incoming debit children and the one optional self contribution, then test the row total conditional on its parent. On a candidate, multiply child messages conditional on its bit, and charge the selected grade. Thus even a star of many row debits is handled without a joint multidimensional table at its center.

For \(D=651039=3\cdot41\cdot67\cdot79\) and \(T=2\), the bank contains the grade-one candidate \(1302079\), which debits all four rows, and its incidence graph is a forest. The row-clique graph contains a \(K_4\); the incidence treewidth is one. The exact spectrum is \((0,1,1)\). The replay below enumerates 20,000 capped cases (\(D\) odd from 1 through 7999 and caps \(1,\ldots,5\)); 13,901 incidence graphs are forests. Their spectra match independent Euler-totient enumeration in all cases. For that finite check an odd preimage at grade at most five has at most five prime factors, so its ratio to its totient is at most the product of \(p/(p-1)\) on the five smallest odd primes, which is below three. This justifies the direct sieve cutoff.

~~~js

function bank(D,T){
 let n=D,F=[];for(let q=3;q<=n;q+=2)if(n%q===0){let e=0;while(n%q===0){e++;n/=q;}F.push([q,e]);}
 let ds=[1];for(let [q,e] of F)ds=ds.flatMap(d=>Array.from({length:e+1},(_,i)=>d*q**i));
 const P=[];
 for(const d of ds)for(let w=1;w<=T;w++){let p=1+2**w*d,ok=true;for(let z=3;z*z<=p;z+=2)if(p%z===0){ok=false;break;}if(!ok)continue;
  let edges=[];for(let i=0;i<F.length;i++){const q=F[i][0];if(p===q)edges.push([i,0,true]);else{let s=d,h=0;while(s%q===0){s/=q;h++;}if(h)edges.push([i,h,false]);}}
  P.push({p,w,d,edges});
 }
 return {F,P};
}
function forest(D,T){
 const {F,P}=bank(D,T),n=F.length, G=Array.from({length:n+P.length},()=>[]);
 for(let i=0;i<P.length;i++)for(let [j,h,own] of P[i].edges){G[n+i].push([j,h,own]);G[j].push([n+i,h,own]);}
 const seen=new Set(),zero=()=>Array(T+1).fill(0n),unit=()=>{let a=zero();a[0]=1n;return a;};
 const add=(x,y)=>x.map((z,i)=>z+y[i]);
 function mul(x,y){const a=zero();for(let i=0;i<=T;i++)if(x[i])for(let j=0;i+j<=T;j++)if(y[j])a[i+j]+=x[i]*y[j];return a;}
 function go(v,par){
   if(seen.has(v))throw 1;seen.add(v);
   const kids=G[v].filter(([u])=>u!==par).map(([u,h,own])=>[u,h,own,go(u,v)]);
   if(v>=n){
    const p=P[v-n];
    let a=unit(),b=zero();b[p.w]=1n;
    for(const [u,h,own,tab] of kids){a=mul(a,tab[0]);b=mul(b,tab[1]);}
    return par===-1?add(a,b):[a,b];
   }
   const target=F[v][1];let a=Array.from({length:target+1},zero);a[0][0]=1n;
   for(const [u,h,own,tab] of kids){
     let b=a.map(x=>mul(x,tab[0]));
     for(let z=0;z<=target;z++)if(own){for(let c=z;c<=target;c++)b[c]=add(b[c],mul(a[z],tab[1]));}
       else if(z+h<=target)b[z+h]=add(b[z+h],mul(a[z],tab[1]));
     a=b;
   }
   if(par===-1)return a[target];
   const [u,h,own]=G[v].find(([u])=>u===par);
   return [a[target], own?a.reduce(add,zero()):a[target-h]??zero()];
 }
 let ans=unit();
 try{for(let v=0;v<G.length;v++)if(!seen.has(v))ans=mul(ans,go(v,-1));}catch(err){if(err===1)return null;throw err;}
 return {hist:ans,arity:Math.max(0,...P.map(p=>p.edges.length)),F,P};
}

let N=3*8000*2**5,p=new Uint32Array(N+1);
for(let i=0;i<=N;i++)p[i]=i;
for(let i=2;i<=N;i++)if(p[i]===i)for(let j=i;j<=N;j+=i)p[j]-=p[j]/i;
const direct=new Map();
for(let i=1;i<=N;i+=2){
 let d=p[i],g=0;while(d%2===0){d/=2;g++;}
 if(d<8000&&g<=5){if(!direct.has(d))direct.set(d,Array(6).fill(0n));direct.get(d)[g]++;}
}
let cases=0,trees=0;
for(let D=1;D<8000;D+=2)for(let T=1;T<=5;T++){
 cases++;const z=forest(D,T);if(!z)continue;
 const want=(direct.get(D)??Array(6).fill(0n)).slice(0,T+1);
 if(String(z.hist)!==String(want))throw Error("spectrum "+D+" "+T);
 trees++;
}
console.log(cases,trees,forest(651039,2).hist.map(String));

~~~
