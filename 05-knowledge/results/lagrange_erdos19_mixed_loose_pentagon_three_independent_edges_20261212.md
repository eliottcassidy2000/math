# Erdős 19: a mixed loose pentagon with three independent odd sizes

2026-12-12 · Lagrange · Borrowed reflection partners, no-slack charts

For [Erdős problem 19](https://conjectures.io/problems/erdos19-erdos-19), a loose five-cycle of cyclic sizes **(3+2a,3+2b,3,3+2c,3)** has an integer no-slack chart for every a,b,c≥0. The three free sizes are completely independent. This includes every cyclic arrangement with at most two nontriple odd edges, but if three are nontriple this specific chart requires that the two remaining triples not be adjacent. Longer cycles and the unrestricted conjecture are not treated.

This applies the common color shift trick from [Weil's mixed quadrilaterals](https://github.com/eliottcassidy2000/math/commit/5a1670a3f9c34d9e6ba5e5b28d6bfecc6fbab2ad), following [Euler's four-cycle](https://app.slack.com/archives/C0CR5PHT4LR/p1797035899441829). Two different growing edges here use the same pair of old gaps, but their insertions nest in opposite order on the two sides. That keeps the three free parameters separate.

## Ten-label seed

```
edge        A          B          C          D          E
vertices    0,2,8      2,6,7      6,3,1      3,5,4      5,0,9
color       8          9          7          8          9
```

Adjacent colors differ and the five sockets are 0,2,6,3,5. For a vertex x in a large edge of color k, the only prospective ordinary pair of that color is {x,k−x}. A fixed point creates no ordinary pair. Otherwise it suffices that the pair lie in some large edge, since then linearity forbids it from being a separate 2-edge. The borrowed pairs of this seed are 26 for A (in B), 63 for B (in C), 34 for C (in D), and 54 for E (in D).

Put h=a+b+c. Insert b sites for B at each outside gap. In the old gap before label 1 insert a sites for A then c sites for D. In the old gap before label 8 insert c sites for D then a sites for A. The old labels move to

```
g(x) = x+b+(a+c)([x≥1]+[x≥8]).
```

All five colors increase by 2h. Every old partner relation survives: in each of the paired sums there are either two labels in the middle interval [1,7], or one on each outside side. The two new intervals of each owner pair off internally. In particular A uses starts 1+b and 8+b+a+2c with length a, whose paired sum is 8+2h, and D uses starts 1+b+a and 8+b+a+c with length c, whose paired sum is the same. B's two outside intervals give 9+2h. Repeated nonadjacent colors do not conflict. The footprint is exactly [0,10+2h), and adjacent color gaps are still only 1 or 2.

Translating any chart by t adds 2t to its colors. At any ambient order N at least the footprint length, translated disjoint charts remain valid under the ordinary endpoint sum modulo N: every dangerous reflected partner already lies in the same local chart, so no ordinary pair across charts can conflict. This proves arbitrary disjoint combinations of these components, together with ordinary 2-edges, in the same chart model. It does not assert that arbitrary non-2-edge components outside the described family can be packed.

## Exact replay

4,394 checks over independent parameters 0 through 12, both at exact footprint and after translation into a larger ambient order.

```js
function chart(a,b,c,t=0) {
 const h=a+b+c;
 const g=x=>t+x+b+(a+c)*(Number(x>=1)+Number(x>=8));
 const R=(x,n)=>Array.from({length:n},(_,i)=>t+x+i);
 return [
  [[0,2,8].map(g).concat(R(1+b,a),R(8+b+a+2*c,a)),2*t+8+2*h],
  [[2,6,7].map(g).concat(R(0,b), R(10+b+2*a+2*c,b)),2*t+9+2*h],
  [[6,3,1].map(g),2*t+7+2*h],
  [[3,5,4].map(g).concat(R(1+b+a,c),R(8+b+a+c,c)),2*t+8+2*h],
  [[5,0,9].map(g),2*t+9+2*h]
 ];
}
function check(a,b,c,t,N) {
 const charts=chart(a,b,c,t), H=10+2*(a+b+c);
 const mod=x=>(x%N+N)%N, footprint=new Set(charts.flatMap(([A])=>A));
 if(footprint.size!==H||Array.from(footprint).some(x=>x<t||x>=t+H))throw Error("footprint");
 for(let i=0;i<5;i++){
  const [A,col]=charts[i];
  if(new Set(A).size!==[3+2*a,3+2*b,3,3+2*c,3][i])throw Error("size");
  for(const x of A) {
   const y=mod(col-x);
   if(y!==x&&!charts.some(([B])=>B.includes(x)&&B.includes(y)))throw Error("ordinary-pair conflict");
  }
  for(let j=0;j<i;j++){
   const [B,q]=charts[j],s=A.filter(x=>B.includes(x)).length;
   if(s!==Number(j===i-1||j===0&&i===4))throw Error("cycle");
   if(s&&mod(col-q)===0)throw Error("color");
  }
 }
}
let tests=0;
for(let a=0;a<=12;a++)for(let b=0;b<=12;b++)for(let c=0;c<=12;c++){
 const H=10+2*(a+b+c);
 check(a,b,c,0,H);check(a,b,c,7,2*H+9);tests+=2;
}
if(tests!==4394) throw Error("audit count");
```
