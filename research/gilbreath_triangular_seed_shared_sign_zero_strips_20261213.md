# Zero-square seed and the common-sign Gilbreath automaton

The [middle-out Pascal atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-middle-out-periodic-zero-frontier.md) reads sign-free parity and marks odd-prime guards separately. The [marked simplex atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-simplex-rows-ternary-budget-and-fifteen-clock.md) reads the corresponding carries. Odd clocks need a common sign register when gluing.

## Four zeros and two triangular rays

On integer cells (i,j), put u=i+j−1 and v=(i−j)/2. Then uv=binom(i,2)−binom(j,2). On the named square {0,1}² the factor pairs are (-1,0),(0,1/2),(0,−1/2),(1,0). Its lines read reflected triangular rays, with sign depending on the axis. Passing from products to [u:v] on the projective line remembers which factor vanished: the read is 0 or infinity. The half step absorbs the parity distinction via 8T_n+1=(2n+1)². Triangular numbers themselves are a double prefix sum of a unit step; simplex dimensions add further summations, while P(s,n)=T_n+(s−3)T_(n−1) extends the seed by constant increments in s. These are two distinct linear rules on the same seed.

## Currying the zero strip

Write A for absolute forward difference. For depth r≥2 and a finite word of at least r+1 top residues, there exists a strictly increasing nonnegative integer lift with A^r identically zero iff one can fill a modular triangle with the prescribed top row, zero bottom, and at every parent pair the signed difference equal to plus or minus the child. The first comparison layer must use plus. Necessity reads the real comparisons. For sufficiency start with literal bottom zeros. Given a nonnegative lifted lower row y and its prescribed signs e, set the upper row by B_(j+1)=B_j+e_j y_j. Choose B_0 in the prescribed class sufficiently large that the entire row is positive. Repeat from bottom to top. The depth-one row is strictly positive, so the top increases. The lifted labels are integers, not necessarily primes.

On reading a new top residue, process its frontier from top to bottom, keeping one previous residue per live depth, plus an initial length counter capped at r. For fixed r and m this curried rule is a finite nondeterministic transducer. Over coprime factors the right operation is the product transducer **with synchronized comparison signs**, followed by CRT; separate acceptance is weaker. In characteristic two the signs collapse and the parity update is the staggered version of Rule 90. This explains exactly why that particular clock can be glued without spending a second sign choice.

## The first shared-sign veto at 15

For depth three, A³x=0 says that A²x is constant. On an increasing lift the residue criterion is Delta²x_i in {+D,−D} for a single D modulo m. For the converse one can simply choose a positive integer D of that residue, choose signs matching the word, then integrate twice with large initial slope. The word (1,1,2,7) mod 15 has second differences 1,4; both are ±1 modulo 3 and both are ±1 modulo 5, but no common D works modulo 15. This veto even applies if all depth-three cells merely vanish mod 15, since then all the magnitudes at depth two have the same residue.

For D a unit one may scale it to 1. Restrict top letters to units (for an actual prime word this applies past 2, 3, 5). The frontier is a second-order graph (a,b)→(b,2b−a±1). With independent signs the mod-3 and mod-5 growth rates multiply. The former is phi (binary runs have length at most two); the latter lies in (1.699191,1.699192). With one shared sign, the mod-15 growth lies in (1.408263,1.408264). This only compares the marked unit branch; nonunit D can have a larger growth rate. The following replay computes strongly connected components by mutual reachability, then certifies the Perron bounds using a strictly positive vector and rowwise rational inequalities; the other components have rate at most one.

```js
function core(m){
 const gcd=(a,b)=>b?gcd(b,a%b):a,U=[...Array(m).keys()].filter(i=>gcd(i,m)===1);
 const S=U.flatMap(a=>U.map(b=>[a,b])), I=new Map(S.map((s,i)=>[s.join(),i]));
 const G=S.map(([a,b])=>[-1,1].map(k=>I.get([b,(2*b-a+k+3*m)%m].join())).filter(i=>i!==undefined));
 const R=G.map((_,i)=>{let q=[i],seen=new Set(q);for(const x of q)for(const y of G[x])if(!seen.has(y)){q.push(y);seen.add(y)}return seen});
 const C=R.map((s,i)=>[...s].filter(j=>R[j].has(i))).filter((s,i)=>Math.min(...s)===i);
 return C.map(s=>s.map(i=>G[i].filter(j=>s.includes(j)).map(j=>s.indexOf(j))));
}
for(const [m,n,l,u] of [[5,16,1699191n,1699192n],[15,50,1408263n,1408264n]]){
 const C=core(m).sort((a,b)=>b.length-a.length), B=C[0];
 if(B.length!==n||C.slice(1).some(g=>g.some(row=>row.length>1)))throw Error("SCC");
 const step=v=>B.map(js=>js.reduce((t,j)=>t+v[j],0n));let v=B.map(()=>1n);
 for(let j=0;j<255;j++)v=step(v);
 if(!step(v).every((w,i)=>l*v[i]<=1000000n*w&&1000000n*w<=u*v[i]))throw Error("ratio");
}
```

The [Chase–Hunter–Tao deterministic criterion](https://arxiv.org/html/2607.08712v1#S1.SS4) singles out long zero or shallow two-height strips under concrete growth and spacing hypotheses. This explicit CRT veto excludes some named strips without measuring integer magnitudes. It does not yet rule out all the strips needed for the prime theorem.
