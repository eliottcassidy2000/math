# Pair cores give the entire fixed-read frontier for the shift-15 flag game

The [four-class joint frontier](https://github.com/eliottcassidy2000/math/blob/2e6fcef1370cdbc0cfda7006b5b22f257f07118c/research/gilbreath-shift-fifteen-joint-two-false-flag-frontier.md) need not enumerate radius-two report neighborhoods to prove its fixed bounds. In all eleven admissible reserve profiles, every collection of loss worlds killing all four classes already contains two that kill all four. This is a property of the actual kill masks, not of binary Hamming balls in general. The shift-15 CRT and four-loss model, including the reduction to exact-size dangerous worlds, are inherited; nothing here certifies prime endpoints or Gilbreath's conjecture.

## Pair multicover and certificates

For each pair of worlds whose kill-mask union is 15, require at least five queried coordinates of their symmetric difference. This suffices by the pair-core check. It is necessary because two binary words have a common report within two changes each exactly when their distance is at most four. For a lower certificate give selected pair edges weight one. If every selected edge needs five hits, the sum of its coordinate multiplicities on the queried labels must be at least five times the number of edges. Sorting the coordinate multiplicities gives an immediate upper bound for a too-small bank.

In the published profile order the sharp fixed depths are 12, 10, 10, 7, 9, 11, 10, 6, 7, 10, 9. The counts of minimum fixed banks on individually named slots are respectively **90, 18, 150, 9, 90, 24, 18, 8, 9, 150, 20**. No actual answer strings are enumerated. The accompanying replay shows which two or three edges give each lower bound and checks one upper witness for each profile. Slot labels 10000+100j+k mean reserve at variable-site index j (zero based), slot k; these are not prime labels.

## The six-read optimum is a four-coordinate hinge

The only two conflict edges compare the world with kill mask 14 to those with masks 13 and 5. Their support differences have intersection {5,10400,10401,10402}, first-only set {11,10300}, and second-only set {3,17,10900,10901}. To meet both five-hit conditions with six reads, take all four common labels and exactly one label from each exclusive set. This gives exactly eight banks for every named realization of the optimal profile. A two-output rule suffices: pick the first CRT class if the report is within two of word 14, and the second color/class otherwise (classes counted from one). In the first branch, any other compatible world has mask 12 and also leaves class one; in the second, masks 12,13,5 cannot kill class two.

Binary Hamming balls do not themselves have pairwise Helly: 000000,111100,110011,001111 have all pair distances four, but every center has average distance three. The transferable test is to check the *obstruction hypergraph on kill masks* before replacing noisy filtering with graph multicover. The [343-site square-sum lift](https://github.com/eliottcassidy2000/math/blob/5bc3ea29025405f21f55cab619fefeddf37cbad1/05-knowledge/results/square15_endpoints_and_343_split_clock_20261209.md) provides the distinction between physical contacts and folded coordinates; independent slots must stay separate here as well. [The three-string closest-string paper](https://www.cs.cityu.edu.hk/~lwang/research/jcss2012.pdf) instead studies search for a common center given arbitrary input words; our graph reduction removes the need for that test on larger collections by checking the union masks, not by assuming a Helly theorem.

## Replay (JavaScript)

The rows are loss-support and kill-mask records extracted from the pinned frontier inputs by the union on identical supports. The certificate entries are pair weights (lexicographic by second, then first world index), upper sum with one too few reads, count, and upper witness.

```js
const rows=[[{"s":[3,11,31,10000],"f":7},{"s":[3,41,10200,10201],"f":12},{"s":[3,10400,10401,10402],"f":14},{"s":[3,10500,10501,10502],"f":3},{"s":[5,17,10900,10901],"f":5}],[{"s":[3,11,31,10000],"f":7},{"s":[3,41,10200,10201],"f":12},{"s":[3,10400,10401,10402],"f":14},{"s":[3,10500,10501,10502],"f":3}],[{"s":[3,11,31,10000],"f":7},{"s":[3,41,10200,10201],"f":12},{"s":[3,10400,10401,10402],"f":14},{"s":[5,17,10900,10901],"f":5}],[{"s":[3,11,31,10000],"f":7},{"s":[3,41,10200,10201],"f":12},{"s":[3,10500,10501,10502],"f":3},{"s":[5,17,10900,10901],"f":5}],[{"s":[3,11,31,10000],"f":7},{"s":[3,10400,10401,10402],"f":14},{"s":[3,10500,10501,10502],"f":3},{"s":[5,17,10900,10901],"f":5}],[{"s":[3,41,10200,10201],"f":12},{"s":[3,5,11,10300],"f":13},{"s":[3,10400,10401,10402],"f":14},{"s":[3,10500,10501,10502],"f":3},{"s":[5,17,10900,10901],"f":5}],[{"s":[3,41,10200,10201],"f":12},{"s":[3,5,11,10300],"f":13},{"s":[3,10400,10401,10402],"f":14},{"s":[3,10500,10501,10502],"f":3}],[{"s":[3,41,10200,10201],"f":12},{"s":[3,5,11,10300],"f":13},{"s":[3,10400,10401,10402],"f":14},{"s":[5,17,10900,10901],"f":5}],[{"s":[3,41,10200,10201],"f":12},{"s":[3,5,11,10300],"f":13},{"s":[3,10500,10501,10502],"f":3},{"s":[5,17,10900,10901],"f":5}],[{"s":[3,41,10200,10201],"f":12},{"s":[3,10400,10401,10402],"f":14},{"s":[3,10500,10501,10502],"f":3},{"s":[5,17,10900,10901],"f":5}],[{"s":[3,5,11,10300],"f":13},{"s":[3,10400,10401,10402],"f":14},{"s":[3,10500,10501,10502],"f":3},{"s":[5,17,10900,10901],"f":5}]];
const cert=[[[0,1,1,0,1],14,90,[3,11,31,41,10200,10201,10400,10401,10402,10500,10501,5]],[[0,1,1,0],9,18,[11,31,41,10200,10201,10400,10401,10402,10500,10501]],[[1,0,1],9,150,[3,11,31,10000,41,10200,10400,10401,10402,5]],[[1,1],9,9,[11,31,41,10200,10201,10500,10501]],[[1,1,1],14,90,[3,11,31,10400,10401,10402,10500,10501,5]],[[0,1,1,0,1],14,24,[3,41,10200,5,11,10400,10401,10402,10500,10501,10502]],[[1,1,0,0],9,18,[41,10200,5,11,10300,10400,10401,10500,10501,10502]],[[1,1],9,8,[3,5,11,10400,10401,10402]],[[1,1],9,9,[41,10200,5,11,10500,10501,10502]],[[1,0,1],9,150,[3,41,10200,10201,10400,10401,10402,10500,10501,5]],[[0,1,0,1],9,20,[3,5,11,10300,10400,10401,10402,10500,10501]]];
for(const [i,W] of rows.entries()){
 const L=[...new Set(W.flatMap(x=>x.s))], E=[];
 for(let a=0;a<W.length;a++)for(let b=0;b<a;b++)
   if((W[a].f|W[b].f)===15) E.push([b,a]);
 for(let m=1;m<1<<W.length;m++){
   let f=0; W.forEach((v,j)=>{if(m>>j&1)f|=v.f;});
   if(f===15&&!E.some(([a,b])=>(m>>a&1)&&(m>>b&1)))throw Error("higher core "+i);
 }
 const D=E.map(([a,b])=>L.filter(q=>W[a].s.includes(q)!==W[b].s.includes(q)));
 const [w,upper,N,first]=cert[i], k=first.length;
 const scores=L.map(q=>D.reduce((tot,d,j)=>tot+(d.includes(q)?w[j]:0),0));
 const top=scores.sort((a,b)=>b-a).slice(0,k-1).reduce((a,b)=>a+b,0);
 if(top!==upper||top>=5*w.reduce((a,b)=>a+b,0)||D.some(d=>first.filter(q=>d.includes(q)).length<5))throw Error("bound "+i);
 let count=0;
 for(let m=0;m<1<<L.length;m++){
   const Q=L.filter((_,j)=>m>>j&1);
   if(Q.length===k&&D.every(d=>Q.filter(q=>d.includes(q)).length>=5))count++;
 }
 if(count!==N)throw Error("count "+i);
}
```
