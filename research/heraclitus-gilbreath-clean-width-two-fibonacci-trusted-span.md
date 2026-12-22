# Width-two clean Gilbreath banks: a Fibonacci determinant and a marked-span correction

[Lagrange's binary atlas](https://github.com/eliottcassidy2000/math/blob/14fc760f6fee7268e719cb83fc67ff21e814edf0/research/lagrange-gilbreath-nine-gap-all-physical-cuts-zero-versus-positive.md) makes connectivity necessary even if the observer wants only zero versus positive on an actual nine-gap prime window, in the worst case over the trusted data. The neighboring [short](https://github.com/eliottcassidy2000/math/blob/abec92b64b71eceb0f974d6bdc1493002926a40a/research/euler-gilbreath-zero-apex-all-cuts-two-through-six.md), [seven-gap](https://github.com/eliottcassidy2000/math/blob/b9fa3acbbe73b31ab8f2facccda4f946ee3bca78/research/hadamard-gilbreath-seven-gap-all-cuts-no-span-and-free-span.md), and [eight-gap](https://github.com/eliottcassidy2000/math/blob/6c1e74e386fc99f10bac1548da57929f156bc25e/research/hardy-gilbreath-eight-gap-all-cut-zero-versus-positive-actual-primes.md) atlases certify the same interpretation where available. We count the size-optimal clean banks under the additional restriction that paid intervals have physical length 1 or 2, tracking the exact number of length-two reads. This is not the unrestricted complete-graph Cayley count or a noisy-bank count.

Let L≥2 be the number of gaps, F_0=0,F_1=1 the Fibonacci numbers, and U_n=F_(n−1)+F_(n+1) the Lucas numbers for n≥1. The number of width-at-most-two optimal clean banks is

- no trusted intervals: F_(2L);
- trusted total span: [5L F_(2L)+4U_(2L)+8(−1)^(L−1)]/25.

At L=9 these are **2,584** and **5,576**. In the trusted-span case the exact counts by number of length-two reads, from zero through eight, are **9,112,553,1380,1835,1256,390,40,1**. Trusting one short unit interval rather than the total span is sensitive to location: at L=9 trusting (0,1) gives 1,597 banks versus 1,156 when trusting (4,5), although the trusted-component sizes are the same.

## Weighted enumeration and arbitrary trusted intervals

Ground H_0 and use the integral unimodular coordinates x_i=H_i−H_(i−1), i=1,…,L. Assign each length-one edge weight one and each length-two edge weight w. Its quadratic form is Σ x_i²+w Σ (x_i+x_(i+1))². Let T be the tridiagonal matrix with ends 1+w, interior 1+2w, and adjacent off-diagonal w. The matrix-tree theorem in these coordinates gives A_L(w)=det T. Equivalently use det(I+wDD^T), where D has rows e_i+e_(i+1). The latter tridiagonal matrix has constant diagonal 1+2w. Its continuant gives A_1=1,A_2=1+2w and A_L=(1+2w)A_(L−1)−w² A_(L−2). Thus

    A_L(w) = Σ_(k=0)^(L−1) binom(2L−1−k,k) w^k.

For a direct verification, the coefficient formula counts length-(2L−2) words of monomers and k disjoint dominoes, with weight w per domino. Their weighted count R_m satisfies R_m=R_(m−1)+wR_(m−2); taking the even subsequence gives precisely the displayed continuant recurrence. At w=1 it is F_(2L).

For a general trusted forest with r edges (select any spanning forest in the trusted graph), put its interval indicator columns u_j in a matrix V; u_j is one on the relevant consecutive increment coordinates, zero elsewhere. Add those edges formally with independent weights y_j. The coefficient of y_1…y_r in det(T+V diag(y) V^T) is exactly the paid weighted spanning-tree polynomial after contraction: a tree containing all the trusted edges corresponds to one tree of the quotient, keeping all labelled parallel paid edges. A trusted edge already in the menu can be added as a formal parallel copy; its paid copy becomes a loop. The determinant lemma gives the general formula

    A_L(w) det(V^T T^(-1) V).

This is a polynomial, evaluated directly where T is invertible and then interpreted identically. For only adjacent trusted intervals the formula simply deletes the associated rows and columns of T. At w=1 a run of r untrusted increments meeting a physical end contributes F_(2r+1); an internal run contributes F_(2r+2), and the factors multiply (unless no coordinate was deleted, when the determinant is F_(2L)). This yields the two single-anchor numbers above.

## Trusted total span explicitly

Take V=1. Let E be the order-(L−1) trailing minor of T. Put h=1+4w. For u=T^(-1)1, T1=h1−2w(e_1+e_L). Its endpoint value is 1/h+(2w/h)[E+(-w)^(L−1)]/A_L by the two endpoint cofactors. Summing Tu=1 and using reflection gives h Σu_i = L+4w u_1. Hence the trusted-span polynomial is

    L A_L/h + [4w A_L+8w²(E+(-w)^(L−1))]/h².

At w=1 the trailing minor is F_(2L−1), and substituting gives the Lucas correction. This exact polynomial is a clean-count identity for all lengths; the binary actual-prime interpretation at additional lengths requires their own all-cut witnesses.

## Exact replay and three archive transfers

The replay checks literal labelled banks, including parallel physical intervals, for L=2,…,9:

```js
function enumerate(L,trust){
 const E=[];for(let i=0;i<L;i++)for(let j=i+1;j<=Math.min(L,i+2);j++)E.push([i,j,j-i-1]);
 const ans=Array(L+1).fill(0);
 for(let m=0;m<1<<E.length;m++){
  let c=0;for(let k=m;k;k&=k-1)c++;
  if(c!==L-trust.length)continue;
  const G=Array.from({length:L+1},(_,i)=>i), find=i=>G[i]===i?i:find(G[i]);
  for(const [i,j] of trust)G[find(i)]=find(j);
  let k2=0, bad=false;
  for(let b=0;b<E.length;b++)if(m>>b&1){
   const [i,j,w]=E[b],x=find(i),y=find(j);
   if(x===y){bad=true;break;}
   G[x]=y;k2+=w;
  }
  if(!bad)ans[k2]++;
 }
 return ans;
}
const F=[0,1];for(let k=2;k<=20;k++)F.push(F.at(-1)+F.at(-2));
const C=(n,k)=>{let c=1;for(let j=1;j<=k;j++)c=c*(n+1-j)/j;return c};
for(let L=2;L<=9;L++){
 const a=enumerate(L,[]),b=enumerate(L,[[0,L]]);
 for(let k=0;k<L;k++)if(a[k]!==C(2*L-1-k,k))throw Error("coefficient");
 const c=F[2*L-1]+F[2*L+1];
 if(25*b.reduce((x,y)=>x+y)!==5*L*F[2*L]+4*c+8*(-1)**(L-1))throw Error("contracted");
 for(let i=1;i<=L;i++)if(enumerate(L,[[i-1,i]]).reduce((x,y)=>x+y)!==F[2*i-1]*F[2*(L-i)+1])throw Error("single anchor");
}
console.log(enumerate(9,[]),enumerate(9,[[0,9]]));
```

- [Tournament end-overlap Fibonacci state](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/tournament_tiling_end_overlap_fibonacci_memory_20261213.md): the order-four strong class has its own Fibonacci transfer while preserving a directed endpoint mark. Here a different continuant acquires a Lucas correction when the endpoints are identified; the two recurrences are not an identification of carriers.
- [Marked Farey norms and square-sum ports](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/first-25-farey-norms-and-square-sum-marks.md): equal norm labels can have different marked overlaps. Similarly equal trusted-component sizes here do not fix the window-limited tree count: the actual placement changes T's principal minors.
- [November two-port unit-distance census](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/two_port_eight_core_20261103/README.md): its marked boundary survives only if actual contacts are preserved. Our determinant weights physical edges before contraction to preserve those contacts, rather than applying a simple-graph formula afterwards.
