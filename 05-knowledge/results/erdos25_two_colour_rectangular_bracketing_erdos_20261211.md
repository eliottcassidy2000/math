# Erdős #25: finite rectangle approximation for two-colour fibres

**PROVED, restricted.** Some two-colour sieves have logarithmic density even when neither of the two recurrent projections is covered almost everywhere. The new sufficient condition uses finite rectangular upper approximation of the actual bipartite incidence. In particular, a nested family of right Haar supports needs only \(O(1/\epsilon)\) rectangles for logarithmic error \(\epsilon\). General [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

## Two-factor setup

Partition the primes into \(\mathcal A,\mathcal B\). Rows are edges \((d,q)\in E\), where \(d\) has prime factors only in \(\mathcal A\) and \(q\) only in \(\mathcal B\). Require \(d\mid n\) and \(q\mid n-1\), a single class modulo \(dq\). Use any finite activation threshold \(T_{d,q}\ge dq\). Decompose the Haar space into the two corresponding compact prime-coordinate factors, with product measure. Put \(A_d=\{d\mid x\}\) on the first factor, \(B_q=\{q\mid y-1\}\) on the second, and \(U=\bigcup_{(d,q)\in E}A_d\times B_q\). The proof also allows a fixed rational affine background \(v_1n-C_1\) on the first side, and \(v_2n-C_2\) on the second, with the relevant \(v_i\) units on the side's moduli; the same affine harmonic substitution applies on each side.

For \(D',Q'\) arbitrary, an upper rectangle is the set
\[
   \left(\bigcup_{d\in D'} A_d\right)\times
   \left(\bigcup_{q\in Q'} B_q\right).
\]
A finite union of upper rectangles has logarithmic density on the integers equal to its Haar width, even if its integral points are not subject to activation. In fact [Davenport–Erdős](https://www.renyi.hu/~p_erdos/1936-04.pdf) gives finite-prefix upper-logarithmic approximation to each marginal union, including after the fixed translation by 1. The omitted mass of the intersection is at most the sum of the marginal omissions. The remaining finite intersections and unions are periodic. This is not an independence assertion on finite integer windows.

**Rectangle criterion.** Suppose there are finite families of upper rectangles which contain every original row cylinder, and whose joint Haar width exceeds \(\mu(U)\) by arbitrarily little. Then the activated union has logarithmic density \(\mu(U)\), and approximates its finite original prefixes in upper logarithmic density. Indeed each such finite cover gives the upper logarithmic bound because every actual hit is in it. Finite original lists give the lower bound, since their delays affect only finitely many terms and their Haar unions exhaust \(U\). Now subtract any finite original union to obtain the prefix approximation statement.

## Nested neighbour unions

Let \(R_d=\bigcup_{q:(d,q)\in E}B_q\) on the right Haar factor. Suppose these sets are totally ordered by inclusion modulo Haar null sets; the actual neighbour lists are **not** required to be nested. For any positive integer \(K\), bin \(d\)'s by \(\lfloor K\mu(R_d)\rfloor\). For each nonempty bin combine all the corresponding \(A_d\)'s as one left side and all their neighbours as one right side. The resulting at most \(K+1\) rectangles contain every actual row cylinder.

To bound their excess, fix a left address \(x\). If there is no active \(A_d\) both sections are empty. Otherwise put \(s(x)=\sup_{x\in A_d}\mu(R_d)\). Since the \(R_d\)'s are nested modulo null sets and countable, their union over active \(d\)'s has measure exactly \(s(x)\). Every bin that is active at \(x\) has upper endpoint at most \(s(x)+1/K\). Its enlarged right section is a union of original right supports with width at most that endpoint, and the enlarged sections remain nested modulo null sets. Their entire union therefore has measure at most \(s(x)+1/K\), not the sum of their errors. Integrating gives global excess at most \(1/K\). The only independence needed here is the decomposition of Haar into left and right prime factors.

A finite union of nested subfamilies is allowed: build the cover in each chain and sum their approximation errors. More generally a finite-width partial order of right supports suffices, by finite Dilworth and the compactness argument extending its chain partition to a countable poset (first identify equal supports modulo null sets). This condition can be checked on unions of multiples rather than edge incidence: for example adding redundant multiples changes the neighbours but not their support.

## Separations

**Both recurrent projections can have large excess.** Take \(D\times Q\) with \(D\) as in the [two-colour log-only example](erdos25_recurrent_core_two_colour_nonrational_erdos_20261211.md), and choose \(Q=\{2\}\cup\{3p:p\in\mathcal B,\ p>3\}\). The right Haar width is \(2/3\): the second family saturates \(1\bmod3\) by the divergent independent prime tags, and adjoining the odds gives exactly \(2/3\). Both divisor families are infinite and each whole marginal recurs in the respective one-sided projection. Their recurrent projections are strictly larger than \(U\) in Haar measure in both orientations, since both marginal widths are strictly between zero and one. One rectangle still gives log density \((2/3)\mu(M(D))\le 1/150\). The \(q=2\) rules continue to catch the earlier high-scale packets, so the upper natural density is at least \(1/24\). This separates the two projection tests applied without refinement; no claim is made that a different factorization could not recover the example.

**Finite edge rectangles cannot solve the entire problem.** Pair consecutive primes \(p_j,q_j\) in an increasing list, assigning the first of each pair to the left and the second to the right. Use only the matching rows \((p_j,q_j)\). These pairs are comparable in size by Bertrand's postulate, each side has divergent reciprocal sum, and after discarding a finite prefix the sum of \(1/(p_jq_j)\) is as small as desired. The activated union therefore has natural density at most that small sum, by counting its reciprocal-summable row tails. Yet any finite edge-rectangle cover has at least one rectangle containing a submatching of divergent reciprocal weight on both sides. Both marginals of that rectangle are Haar-full by finite CRT, so its bill is 1. This concerns finite **edge** rectangles; it does not rule out other upper covers, which can combine the remaining reciprocal-summable rows directly.

## Finite replay

The test generates genuinely different nested right supports and verifies the upper cover and pointwise \(1/K\) budget cell by cell, including cases with strict excess.

```js
const D=[2,4,7,8,14,28,56], Q=[9,15,11,3,5,33,45];
const L=56,R=495; let seed=17;
const rand=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>9)%n;
let cells=0,points=0,strict=0;
for(let t=0;t<22;t++){
 const qs=Q.slice().sort((a,b)=>a-b);
 for(let i=qs.length-1;i>0;i--){const j=rand(i+1);[qs[i],qs[j]]=[qs[j],qs[i]];}
 const bank=D.map(()=>qs.slice(0,1+rand(qs.length)));
 const mark=(y,q)=>y%q===1;
 const sizes=bank.map(row=>Array.from({length:R},(_,y)=>y).filter(y=>row.some(q=>mark(y,q))).length);
 for(const K of [1,2,3,5,11,19]){
  const bins=new Map(), which=sizes.map(v=>Math.floor(K*v/R));
  for(let i=0;i<D.length;i++)bins.set(which[i],[...new Set([...(bins.get(which[i])||[]),...bank[i]])]);
  let extra=0;
  for(let x=0;x<L;x++){
   const active=D.map((d,i)=>x%d===0?i:-1).filter(i=>i>=0);
   let cell=0;
   for(let y=0;y<R;y++){
    const hit=active.some(i=>bank[i].some(q=>mark(y,q)));
    const cover=active.some(i=>bins.get(which[i]).some(q=>mark(y,q)));
    if(hit&&!cover)throw Error("upper cover");
    cell+=Number(cover&&!hit);points++;
   }
   if(K*cell>R)throw Error("local bin budget");
   if(cell)strict++;
   extra+=cell;cells++;
  }
  if(K*extra>L*R)throw Error("global budget");
 }
}
console.log({cells,points,strict});
```

Output: `cells=7392, points=3659040, strict=782`.
