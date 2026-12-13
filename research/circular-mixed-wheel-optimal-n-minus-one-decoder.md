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
