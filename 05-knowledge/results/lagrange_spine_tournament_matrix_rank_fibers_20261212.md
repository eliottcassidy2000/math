# A single ordinary tournament can hide a linear range of gluing ranks

Eliott’s two-tiling prompt, 2026-12-12. This uses the Hamiltonian-spine indexing in the seminar’s matrix dictionary and separates the marked matrix from its image in the ordinary tournament metagraph. “Ordinary class” is the isomorphism class counted by [A000568](https://oeis.org/A000568).

## Dictionary and obstruction

For a directed Hamilton path on N vertices in a tournament, let b(i,j) be 1 if the chord from path position i to position j+1 is reversed, for 0 ≤ i < j < N−1. Fixing the path as the ordering, its (N−1 choose 2) chord bits are independent, so two such charts give exactly the off-diagonal cells of an (N−1)-square Boolean matrix M: use the first spine above the diagonal and the transpose of the second spine below. Put 0 on the diagonal. This is a bijection on marked charts, not on ordinary classes.

**Theorem.** For every N≥6, put k=floor((N−2)/4) and r=N−2−4k. There is a strong ordinary tournament T_N, a fixed Hamiltonian spine in the lower tiling, and 2^k choices of upper spine, all on T_N and all with the same start and finish. Among these matrices, for every 0≤h≤k exactly C(k,h) of the selected spines yield
```
rank M   = 2+2k+h
χ_M(t)   = (t²−1)t^r [t(t²−2)]^(k−h) [t³−t−1]^h
tr(M²)   = 2+4k−2h
tr(M³)   = 3h.
```
In particular, conditional on these upper spines taken uniformly, the rank offset is exactly Binomial(k,1/2). The statement does not say the selected spines exhaust the fiber. The loss persists even when the two unmarked halves are not just isomorphic but literally the same tournament on the same vertices. For r=0 one fixed pair of classes hides both a singular and an invertible matrix; for every r the rank gap grows linearly with N.

**Proof.** On ordered vertices 0,1,2,3 let all arcs point forward except 3→0 and 3→1. The paths P=(0,1,2,3) and Q=(0,2,3,1) are directed. In chord order (0,2),(0,3),(1,3), their backward words are respectively (0,1,1) and (1,0,1). Fix P below and choose P or Q above. The matrices, on three ports, are
```
z=0:  0 0 1     z=1:  0 1 0
      0 0 1           0 0 1
      1 1 0           1 1 0
```
Their characteristic polynomials are t(t²−2) and t³−t−1. Their ranks are 2 and 3. The second board has one directed 3-cycle while the first has none.

Take k ordered copies of this four-vertex block, with all interblock arcs forward; use r intervening singleton positions after the blocks. Add a first vertex a and a last vertex b with all these new arcs forward except b→a. Every constructed path starts at a and ends at b, giving a directed Hamilton cycle after appending b→a and hence strong connectivity. The chord for b→a gives a fixed reciprocal pair on the *first and last ports*, disjoint from internal block ports. Each block contributes its own three ports; any cross-block chord is forward, so the remaining r ports are zero. Permuting the ports puts M in direct sum of the fixed reciprocal pair, the k small boards, and the r zero ports. This proves all formulas.

**Minimal obstruction.** For N≤3 there is at most one chord per chart. At N=3 the transitive and cyclic classes have backward words 0 and 1, respectively, for every directed Hamiltonian spine. Thus the chart-to-class forgetting map does preserve the matrix at those sizes. The four-vertex fixture is the first possible obstruction: rank, characteristic polynomial and even the first nontrivial trace already fail to descend.

## A label-free replacement

To retain spectral data on the ordinary pair, use the *fiber polynomial*
```
F(S,T;z) = sum_{P in H(S), Q in H(T)} z^rank M(P,Q)
           / (|Aut(S)| |Aut(T)|),
```
where H denotes directed Hamilton paths as ordered vertex lists. Each automorphism acts freely on a directed path, and the board is invariant under that action in each half. Thus the quotient weights are integers and count exactly the distinct boards over the pair of isomorphism classes. The same averaging recipe works with a characteristic-polynomial histogram, but it does not manufacture a canonical matrix. In the construction, our selected upper paths (with one fixed lower board) already give the sub-polynomial z^(2+2k)(1+z)^k, since they have pairwise distinct backward charts.

The analogy to a two-sided Frobenius comparison is limited but testable: the two isomorphism classes of endpoints need not determine data carried by a comparison. Here the missing data can change O(N) rank directions even with fixed endpoints of each path. This is not an absolute shtuka construction or an arithmetic descent theorem.

## Exact replay

The following independently constructs the tournament and the boards, verifying rank and the first two nontrivial traces for all 248 selected boards through N=25.

```js
const check=(x)=>{if(!x)throw Error("failed");};
const old=(a,b)=>a<b ? !((a===0&&b===3)||(a===1&&b===3)) : !old(b,a);
const p=[0,1,2,3], q=[0,2,3,1];
const rank=(a)=>{a=a.map(r=>r.slice());let j=0;
  for(let i=0;i<a.length;i++){const k=a.findIndex((r,k)=>k>=j&&r[i]!==0);if(k<0)continue;
    [a[j],a[k]]=[a[k],a[j]];for(let k=j+1;k<a.length;k++)if(a[k][i]){
      const x=a[j][i],y=a[k][i];for(let h=i;h<a.length;h++)a[k][h]=a[k][h]*x-a[j][h]*y;
    }j++;
  }return j;};
let checked=0;
for(let n=6;n<=25;n++){
  const k=Math.floor((n-2)/4), base=Array.from({length:n},(_,i)=>i);
  const f=(a,b)=>a>b?!f(b,a):a===0&&b===n-1?false:
    a>0&&b<=4*k&&Math.floor((a-1)/4)===Math.floor((b-1)/4)?old((a-1)%4,(b-1)%4):true;
  for(let s=0;s<1<<k;s++){
    const x=base.slice(); for(let b=0;b<k;b++)for(let j=0;j<4;j++) x[1+4*b+j]=1+4*b+((s>>b&1)?q:p)[j];
    check(x.slice(1).every((y,i)=>f(x[i],y)));check(base.slice(1).every((y,i)=>f(i,y)));check(f(n-1,0));
    const a=Array.from({length:n-1},(_,i)=>Array.from({length:n-1},(_,j)=>
      i===j?0:i<j?+!f(x[i],x[j+1]):+!f(j,i+1)));
    const h=s.toString(2).split("1").length-1;
    check(rank(a)===2+2*k+h);
    let s2=0,s3=0;for(let i=0;i<a.length;i++)for(let j=0;j<a.length;j++)if(a[i][j]){
      s2+=a[j][i]; for(let w=0;w<a.length;w++)s3+=a[j][w]*a[w][i];}
    check(s2===2+4*k-2*h);check(s3===3*h);checked++;
  }
}
console.log(checked+" boards checked");
```


## Full endpoint-fixed fiber and its prime dependence

Now allow *both* paths to vary, requiring only that they start at a and end at b. Deleting those endpoints from either path leaves an ordered traversal of the four-vertex blocks and singletons: interblock arcs all point forward, so once a path leaves a block it cannot revisit it. Each four-vertex block has precisely the five Hamilton charts with masks 2,3,5,6,7 (least significant bit is chord (0,2), then (0,3), then (1,3)). One can check the five paths explicitly on the original four vertices: (0,1,2,3), (0,2,3,1), (1,2,3,0), (2,3,0,1), (3,0,1,2). Their chord masks are pairwise different. The 25^k resulting boards are distinct and give the entire fiber with these endpoints.

Write 110, 111 and 112 for the three Smith lists (including a zero when present). Over one block the table is:

```
        2    3    5    6    7
  2   110  110  111  110  111
  3   110  110  111  110  111
  5   111  111  110  111  111
  6   110  110  111  110  111
  7   111  111  111  111  112
```

For upper and lower bits (a,b,c) and (d,e,f), respectively, the matrix has rows (0,a,b), (d,0,c), (e,f,0). Its determinant is ace+bdf. With these masks some two-by-two minor is always ±1: if a=d=1 or c=f=1 use the obvious reciprocal pair, and otherwise use b=e=1 if available. The remaining cases have one mask equal to 5 and the other equal to 2, or vice versa, and have determinant 1. Thus the table follows by inspecting the two three-cycle terms.

Let u count additional zero Smith factors and v count factors equal to 2. The exact bivariate count is (10u+14+v)^k, not counting the r fixed zeros. All other factors are units including the two at the fixed reciprocal pair. At N=4k+2 this gives an invertible fraction (3/5)^k over every field of odd characteristic or characteristic zero, and (14/25)^k in characteristic 2. Given that a board is rationally invertible, its determinant has absolute value 2^B with B distributed as Binomial(k,1/15). In particular it fails invertibility at 2 with conditional probability 1−(14/15)^k, which tends to 1. No odd prime ever distinguishes the rationally invertible boards in this family. This is a property of this endpoint-fixed fiber, not a statement about typical unmarked tournaments.
