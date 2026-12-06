# A coordinated spoke makes the neutral +2 splice survive at every height

This extends the physical (43,43,43,45) square in [SPLICE.md](SPLICE.md). Simply keeping the old contacts fails already at a two-vertex extension. We can fix it by letting one extra spoke change with the first mark, with no new independently controlled edit.

Start with the six-vertex increasing tournament with arcs {0,4}, {0,5}, {1,3} and {1,5} reversed (mask 344). Add a transitive block Q of k≥1 fresh vertices with identical old contacts. Each vertex of Q beats 2 and 4 and loses to every other old vertex. Make two binary bundles, independently:

1. Toggle {0,1} and **all** the arcs between 0 and Q. Equivalently the common set of old vertices beaten by Q becomes {0,2,4}.
2. Toggle just {3,5}.

The four actual tournaments are strong: at k=1 all seven vertices mutually reach one another (the short certificate below), and substituting a nonempty tournament for that vertex preserves strong connectivity. For every k≥1 the resulting path counts are

    (B_k, B_k, B_k, B_k+2),     B_k = 36·3^k + 18·2^k − 11.

In particular the first six counts are not needed to infer this: a fixed structural certificate works at every length. The first pairs are (133,135), (385,387), (1105,1107). This extends the signed correction to an infinite family, not to every absolute center.

## Why this is an all-size calculation rather than a fit

Remove the ordered vertices of Q from a Hamiltonian path, leaving a permutation of the six old vertices. Each run of Q occupies one gap in that permutation, including the outer two gaps. A bad consecutive old arc forces such a run, and if the two contacts cannot support it the permutation is invalid. A good old arc may optionally support a run exactly when it is fed by its left vertex and feeds its right vertex. The start/end tests simply omit the missing contact. If r gaps are mandatory and o optional, the number of indistinguishable j-run patterns is binom(o,j−r). Sum it over the old permutations to obtain a_j, including their statuses for every setting. The path with k actual Q vertices is counted by summing a_j·j! S(k,j), where S is the Stirling number of the second kind: assign the k distinct vertices onto the j nonempty labelled runs, then each run is ordered uniquely by the transitive block. This is a bijection in both directions.

There are at most four slots because at least j−1 different old vertices must be beaten by Q and that set has size at most three. For bundles (00,10,01,11) the exact (a1,a2,a3,a4) are

    (133,126,36,0)  (133,126,36,0)
    (133,126,36,0)  (135,126,36,0).

Thus no higher coefficient changes, and the j=1 factor is exactly one at every nonempty k. Substituting 2! S(k,2)=2^k−2 and 3! S(k,3)=3^k−3·2^k+3 gives the asserted rule. Without the coordinated reversal at 0 the second and fourth columns would be (133,124,32,0) and (135,126,32,0). The constant +2 still looks right at height one, but is not protected against the repeated block. The mixed difference would be 2+2(2^k−2), already 6 at k=2. Meanwhile the joint setting minus the baseline would be 2−4(3^k−3·2^k+3), already −22 at k=3. Those are different diagnostics.

The principle is to compare *profiles by number of recontacts*, rather than compare the count at a chosen height or try to hold the contact mask fixed. A seam variable can move an old orientation and one whole column of new orientations together; then we only need equality of the higher profile and a change in the coefficient of the single visit. The four columns here are realized by two edge-disjoint edit bundles, not independently picked paths or an arithmetic interpolation.

## Replay

Run with Node (no external packages):

```js
const permutations=a=>!a.length?[[]]:a.flatMap((v,i)=>permutations(a.filter((_,j)=>i!==j)).map(q=>[v,...q]));
const E=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
function arc(m,u,v){return u>v?!arc(m,v,u):!(m>>E.findIndex(([a,b])=>a===u&&b===v)&1);}
const P=permutations([0,1,2,3,4,5]);
const C=(n,k)=>k<0||k>n?0:k===0?1:C(n-1,k-1)*n/k;
function profile(m,c){
 const q=v=>!!(c>>v&1),h=[0,0,0,0];
 for(const w of P){
   let opt=+q(w[0])+!q(w[5]),req=0,valid=true;
   for(let i=0;i<5;i++){
     const bridge=!q(w[i])&&q(w[i+1]);
     if(arc(m,w[i],w[i+1]))opt+=bridge;
     else if(bridge)req++;
     else {valid=false;break;}
   }
   if(valid)for(let j=1;j<=4;j++)h[j-1]+=C(opt,j-req);
 }
 return h;
}
function ext(m,c,k){
 const n=6+k, N=1<<n, dp=Array.from({length:N},()=>Array(n).fill(0));
 const a=(u,v)=>u>=6?(v>=6?u<v:!!(c>>v&1)):v>=6?!(c>>u&1):arc(m,u,v);
 for(let start=0;start<n;start++){
   dp[1<<start][start]=1;
   if(k===1){
     let seen=new Set([start]);for(const u of seen)for(let v=0;v<n;v++)if(u!==v&&a(u,v))seen.add(v);
     if(seen.size!==n)throw Error('strong connectivity');
   }
 }
 for(let s=1;s<N;s++)for(let u=0;u<n;u++)if(dp[s][u])
   for(let v=0;v<n;v++)if(!(s>>v&1)&&a(u,v))dp[s|1<<v][v]+=dp[s][u];
 return dp.at(-1).reduce((a,b)=>a+b,0);
}
[[344,20],[345,21],[8536,20],[8537,21]].forEach(([m,c],j)=>{
 const h=profile(m,c);
 if(h.join()!==[j===3?135:133,126,36,0].join())throw Error('profile');
 for(let k=1;k<=6;k++)
   if(ext(m,c,k)!==36*3**k+18*2**k-11+(j===3?2:0))throw Error('literal extension');
});
if(profile(345,20).join()!=='133,124,32,0'||profile(8537,20).join()!=='135,126,32,0')throw Error('uncoordinated hostile');
console.log('PASS: every profile, strong-order-seven base, and independent k=1..6 literal DP');
```
