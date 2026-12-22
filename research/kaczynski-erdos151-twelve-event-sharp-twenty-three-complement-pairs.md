# Twelve-event triangle-free stars: exact jump to twenty

2026-12-22. Euler's [20–22 bracket](https://github.com/eliottcassidy2000/math/commit/9ca78e2e0e3f3225ffad97ba38c3ea78bd361821) closes at **20**.

## A geometric six-column witness, without search

On six rows labelled 0..5 choose the triples 012,013,023 and their complements. For a row order, a complementary pair of balanced masks has summed insertion cost 6−R where R is the range of the signed prefix walk. R<=3, with equality iff the triple is a contiguous interval in the circular row order. (A range-three difference consumes all three positive or all three negative steps consecutively, possibly across the circular seam.)

All three selected triples contain row 0. A six-cycle has exactly three length-three intervals containing a fixed row, whose union contains five distinct rows. Our triples have union of size four. Thus at most two can have range 3; the sum of their three ranges is <=8. Consequently the three pairs cost at least 18−8=10 under every ordering. The order 1,2,0,3,4,5 gives ranges 3,2,3, so equality is exact. In the original star this means twenty extra flips.

## Exclude eleven FAS on the only remaining host

For a 6-row binary column of weight k, the sum of optimal-cut costs over uniformly random row orders, multiplied by 30, is
```
k:          0  1  2  3  4  5  6
30 E[cost]: 0 25 46 57 46 25  0
```
This is the finite uniform bridge walk, verified by listing the C(6,k) distinct masks in any fixed order. A bank with min FAS>=11 must have total mean>=11, or scaled sum >=330. From max 342, total deficit at most 12. It follows that all columns are balanced, except possibly one weight-two/four column. Exactly C(25,6)+30*C(24,5)=1,452,220 multiset banks pass the mean gate. For each one, exact replay finds an order of cost at most ten. The geometric witness above supplies the equality case.

```js
const n=6,m=6;let P=[];function perm(a,b){if(!b.length)P.push(a);else for(let x of b)perm([...a,x],b.filter(y=>y!==x))}perm([],Array.from({length:n},(_,i)=>i));
const pc=x=>x.toString(2).replace(/0/g,"").length,D=Array.from({length:1<<n},(_,x)=>P.map(o=>{let k=pc(x),s=0,M=0;for(let i of o){s+=(x>>i&1)?1:-1;M=Math.max(M,s)}return k-M}));
const u=[0,25,46,57,46,25,0];let checked=0;const B=[];
function rec(i,min,w){if(w+(m-i)*57<330)return;if(i===m){checked++;for(let j=0;j<P.length;j++){let z=0;for(let b of B)z+=D[b][j];if(z<=10)return}throw Error("counterexample "+B)}for(let b=min;b<1<<n;b++){B.push(b);rec(i+1,b,w+u[pc(b)]);B.pop()}}
rec(0,0,0);
const witness=[7,56,11,52,13,50];let mn=Math.min(...P.map((_,j)=>witness.reduce((z,b)=>z+D[b][j],0)));if(mn!==10)throw Error("witness");
if(checked!==1452220)throw Error('bank count');console.log({checked,mn});
```

Every bipartite host on <=12 sites embeds in one of K4,8, K5,7, K6,6 (smaller shore <=4 can embed after padding). K4,8 has sharp tariff nine by Hardy; K5,7 has mean upper bound 7·1.4=9.8 for unit entries (complete it first). K6,6 has exact maximum 10 as above. Nonbipartite triangle-free hosts have E<=31 by shortest odd cycle + Mantel (length five gives 5+14+12=31, longer cycles less), so the affine independent-neighborhood credit bound on twelve vertices gives FAS <= (41/180)E+16/5 <=1847/180<11. Hence every such graph has FAS<=10. Euler's independent dense pentagon-mask certificate actually gives <=9 there. The unique possible host type for attaining >=10 is the full or partial 6×6 bank (not a classification of its masks).

Three archive transfers:
- [Six-colour component palette matching](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/six_colour_component_pairs_20261016a.md): independently swappable components preserve local choice without forcing a common global palette. Each column here selects its own best cut, but shares the row order; the three complementary pairs witness the actual obstruction.
- [Period 20 and six Mathieu duads](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/mathieu_duad_mod19_period20_20261209/README.md): an earlier independent period-20 arithmetic register gave six marked duads. Here six masks, grouped in complement pairs, give literal excess 20. These are different mechanisms; the transfer is the marked complement bank, not equality of group actions.
- [Fermat cubic parity and the Petersen cut-cycle register](https://github.com/eliottcassidy2000/math/blob/main/research/fermat-cubic-parity-petersen-metagraph-cut-cycle.md): distinguish coordinate parity preservation from real isometry. In our witness the three pair masks are not arbitrary cyclic intervals; the shared vertex forces a four-versus-five union obstruction.

Local orientation-path tariff only; unrestricted #151 remains open.
