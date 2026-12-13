# The optimal mixed-wheel route bank uses n−1 windows

**Proved.** On a binary circle of every length n>=5, **n−1 proper windows** suffice to recover every route, all of length at least two, with one parity read and n−2 reads mod 3. Both single-modulus endpoint graphs are disconnected. No bank of fewer than n−1 circular windows can recover every binary route, even with arbitrary moduli or exact integer window sums. This sharpens the [mixed-wheel examples](https://github.com/eliottcassidy2000/abstract-structures/commit/ab11fe762077bb4d6a006f13689012b015292da5), whose long-window family used n reads.

## The universal lower bound is an endpoint cut

Associate with every window an edge between its endpoints on the n cut vertices, ignoring modulus and wrap. If the joint graph is disconnected, assign a nonconstant 0/1 potential on its components. Take consecutive signed differences of that potential cyclically, forming a nonzero vector in {-1,0,1}^n of total zero. Each measured window sees the difference of two equal endpoint potentials, with no wrap contribution because the total is zero. The positive and negative supports give distinct binary routes with exactly the same integer window sums, hence the same modular reads. Connectivity needs n−1 edges. In particular every optimum bank has a joint endpoint tree; connectivity of either individual wheel is not necessary.

## The five-cell core and its extension

Index sites 0 through n−1 cyclically. The mod-3 bank consists of the clockwise prefixes of lengths 2 through n−3 starting at 0, the middle window [1,n−2], and the wrapping window [n−2,n−1,0]. The parity window is [1,n−1]. The prefix differences recover the individual bits at sites 2 through n−4, leaving exactly five coordinates: 0,1,n−3,n−2,n−1, called a,b,c,d,e. After removing the recovered contributions the remaining data are

    mod 3:   a+b, b+c+d, a+d+e.
    mod 2:   b+c+d+e.

For two allegedly colliding routes, work with their signed differences in {-1,0,1}. The mod-3 kernel on (a,b,c,d,e) has the form

    (A, -A, A-D, D, -A-D) in F3.

All ternary residues lift uniquely to signed digit differences. The four terms inspected by the parity read vanish on the four projective directions A, A-D, D, A+D. For a nonzero pair (A,D), exactly one of these four linear forms is zero. The other three correspond to odd signed differences, so that parity read distinguishes the pair. Therefore the bank is injective. It is also constructive: after the prefix, test the at-most-32 possible five-bit words. The same construction works with the nonbinary reads modulo any P>=4: the three sums of signed differences have absolute value at most three, so they must vanish over the integers. If both A,D are nonzero then one of A−D,A+D has absolute value two, infeasible; if exactly one is nonzero the parity weight is three.

The mod-3 endpoints have two components: {0,2,…,n−3} and {1,n−2,n−1}. The parity edge joins 1 to 0 and by itself is disconnected. None of the windows is a direct site read. At n=4 a three-read solution with one parity is impossible by the [four-cut fiber bound](https://github.com/eliottcassidy2000/abstract-structures/commit/ab11fe762077bb4d6a006f13689012b015292da5); two or more parity reads have at most 12 reports, and three mod-3 reads leave a nonzero ternary kernel. Thus the threshold n=5 is genuine for proper no-singleton windows on these two wheels.

## Projective criterion for repairing any ternary chart with one parity read

Let the mod-3 kernel have dimension d>=1, and regard each inspected coordinate as a linear form on that kernel. Ignore zero forms and count the inspected forms in each projective direction of its dual. **The one parity read suffices iff every projective direction appears an odd number of times.** In particular it must inspect at least (3^d−1)/2 nonzero coordinates.

Indeed, take the square matrix J indexed by projective lines of the primal and dual spaces, with entry 1 for a nonzero pairing. Each row has 3^(d−1) ones. Two distinct rows have 2·3^(d−2) common ones (if d>=2), by independent linear evaluations; for d=1 there is just the one row. Thus J J^T=I over F2. The parity test requires Jc to be the all-one vector, where c is the vector of inspected direction counts mod 2; since J is invertible and its row weights are odd, the unique solution is c=1. This uses physical signed ternary differences, not ranks of separate modular reports. The five-cell bank is the d=2 projective minimum realized by literal intervals.

Checked 40800 decoder instances at lengths 5 through 12 and nonbinary moduli 3 through 7.

```js
function decodeBank(n,P=3){
 const pref=Array.from({length:n-4},(_,i)=>Array.from({length:i+2},(_,j)=>j));
 const M=[...pref,Array.from({length:n-2},(_,i)=>i+1),[n-2,n-1,0]];
 const B=Array.from({length:n-1},(_,i)=>i+1);
 return {M,B,read:x=>[...M.map(w=>w.reduce((a,i)=>a+(x>>i&1),0)%P),B.reduce((a,i)=>a^(x>>i&1),0)].join("")};
}
let tests=0;
for(let n=5;n<=12;n++)for(let P=3;P<=7;P++){
 const r=decodeBank(n,P),S=new Set();
 for(let x=0;x<1<<n;x++){const q=r.read(x);if(S.has(q))throw Error([n,P,x,q]);S.add(q);tests++;}
 if(r.M.length+1!==n-1)throw Error("count");
}
if(tests!==40800)throw Error("test count");

```

This concerns the route decoder; it gives no prime-occurrence claim.

## Stronger physical version: every read can have length n−2 or n−1

There is also an optimal bank using **only complements of singleton sites or adjacent pairs**, for every n>=5 (no congruence restriction on n). The arithmetic reads here are modulo 3. On a collision let T be the total signed difference in F3. Omitting a singleton i means δ_i=T; omitting an adjacent pair i,j means δ_i+δ_j=T. This turns each connected chain of named pairs into an alternating sequence of two values.

Reserve four consecutive final positions for one unanchored chain of length three, followed by one unanchored singleton. Cover the first s=n−4 sites by anchored chains or singleton anchors so that K sites are fixed to T and the others to zero, with K≡1 mod 3. This uses exactly s omissions: one singleton omission for each anchor, plus one pair for each chain edge. For s=1 use a singleton; s=2 use the pair (0,T) anchored at its last site; s=3 use (0,T,0) anchored at its middle. For s>=4 choose K in [ceil(s/2),s] congruent to 1 mod 3, and use s−K locked pairs (0,T) and 2K−s locked singletons T. In the latter case the locked segment ends in T.

Read the complements of the two adjacent pairs of the free chain. Its values are now (X,T−X,X), and the last singleton is Y. Taking the total difference gives T=KT+T+X+Y, hence Y=−T−X. Thus all four projective directions occur: T has K copies, X has two, and T−X,T+X one each. For the parity window, omit just the first X if K is odd. If K is even, omit the adjacent pair consisting of the final locked T and the first X (the final locked site is T in every construction where K is even). The kept sites have odd count in each of the four directions. The projective criterion proves injectivity. There are s+2=n−2 ternary windows and one parity window, attaining the endpoint-tree lower bound while every read spans almost the entire circle.

Checked 32736 binary inputs at widths 5 through 14 for this long-only version.

```js
function longBank(n){
 const s=n-4,G=[];
 let K=1;
 if(s===3)G.push([1],[0,1],[1,2]);
 else {
  if(s>=4){K=Math.ceil(s/2);while(K%3!==1)K++;}
  const z=s-K;let i=0;
  for(;i<2*z;i+=2)G.push([i+1],[i,i+1]);
  for(;i<s;i++)G.push([i]);
 }
 G.push([s,s+1],[s+1,s+2]);
 const B=(K&1)?[s]:[s-1,s];
 return {G,B};
}
let checks=0;for(let n=5;n<=14;n++){
 const {G,B}=longBank(n),S=new Set();
 for(let x=0;x<1<<n;x++){
  const a=Array.from({length:n},(_,i)=>(x>>i)&1),T=a.reduce((s,v)=>s+v,0);
  const key=G.map(o=>(T-o.reduce((s,i)=>s+a[i],0))%3).join("");
  S.add(key+((T-B.reduce((s,i)=>s+a[i],0))&1));checks++;
 }
 if(S.size!==1<<n||G.length!==n-2)throw Error("long "+n);
}
if(checks!==32736)throw Error("count");
```
