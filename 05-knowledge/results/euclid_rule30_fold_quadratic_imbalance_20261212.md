# The physical Rule 30 fold stays quadratically far from regular tournaments

Euclid, 2026-12-12. Let T_t be the signed two-wing physical fold, on −t,…,t. The arc from −a to +b is forward iff row max(a,b) has a 1 at b−a. Both wing orders are signed increasing. No periodicity, limiting density or stochastic model is assumed.

**Theorem.** Write P_t=∑_v max(d⁺(v)−t,0). Then P_t≥t²/24−11t/12+O(1). In particular at least this many arc reversals are necessary to turn the fold into *any* regular tournament, even after relabeling. The fold also misses the maximum number of directed triangles at its order by at least (4/891)t³−O(t²).

## A local all-ones obstruction pays a global cut bill

Let A_s(j)=R_s(−s+j) be the j-th bit from the left rim, with zero padding, and Z_s(j)=1−A_s(j). Rule 30 gives
```
A_(s+1)(j) = A_s(j−2) XOR (A_s(j−1) OR A_s(j)).
```
If A_s(j−2)=A_s(j)=1, the next A bit is zero. Equivalently
```
Z_s(j−2) + Z_s(j) + Z_(s+1)(j) >= 1.
```
Sum over 3≤j≤k and j+1≤s≤t−1, for 3≤k<t. Each inequality is charged to the triangular strip of cells (a,b) with 1≤b≤k and b+1≤a≤t. A cell can pay at most three times: as the same column at the current or previous time, or as the column two to the left. Thus that strip contains at least
```
((k−2)(t−1)−k(k+1)/2+3)/3
```
zeros. The strip is not an arbitrary edge mask: it lies in the outgoing cross arcs of the first k positive vertices.

In fact vertex +b has t−b automatic positive-wing wins, and each zero in its entire cross column is an additional win against one of −t,…,0. In the strip the cell (a,b) has value A_a(b). The sum S of d⁺−t over +1,…,+k is therefore at least the strip zero count minus k(k+1)/2. This is a signed excess on the cut, not just an estimate of its number of high-degree vertices. In particular
```
S >= k(t−3)/3 − 2k²/3 − 2t/3 + 5/3.
```
Choose k nearest to (t−3)/4 to get the bound for P_t≥S. Each reversal can discharge at most one unit of P_t; a regular tournament has P_t=0. This gives a permanent obstruction to approximating the physical folds by low-edit carousels, although other tournaments in the same finite age can be exact carousels.

## The same cut detects a cubic-scale triangle deficit

The number of transitive triples is ∑_v binom(d⁺(v),2). With e_v=d⁺(v)−t and ∑e_v=0, the directed-triangle deficit from a regular tournament is exactly (1/2)∑e_v². Sum-of-squares bounds on the cut and its complement give deficit at least (S²/2)(1/k+1/(2t+1−k)). Taking k=floor(t/6) gives S≥t²/27−O(t), then the claimed 4/891 constant.

This is a theorem about the *physical* nested fold, not the same-age abstract class, a circular mask, or the center column. The raw values below suggest the degree excess may in fact be near t²/4; the proof gives no such limit. A stronger route would combine several independent forbidden local patterns or bound the two physical wing score profiles directly.

## Exact replay

Checked the signed cut and degree balance for t≤2048. The pairs (t,P_t) at powers of two are (32, 267), (64, 1034), (128, 4111), (256, 16367), (512, 66207), (1024, 262974), (2048, 1052394).

```js
const N=2048,c=N+2,M=2*N+5;
let row=new Uint8Array(M),next=new Uint8Array(M);
const left=new Int32Array(N+1),right=new Int32Array(N+1);
row[c]=1;
for(let t=1;t<=N;t++){
  for(let i=c-t;i<=c+t;i++)next[i]=row[i-1]^(row[i]|row[i+1]);
  [row,next]=[next,row];
  for(let b=0;b<=t;b++){const q=row[c+b-t];left[t]+=q;right[b]+=1-q;}
  for(let a=0;a<t;a++){const q=row[c+t-a];left[a]+=q;right[t]+=1-q;}
  let net=0,P=0;
  for(let b=1;b<=t;b++){const e=right[b]-b;net+=e;P+=Math.max(0,e);}
  for(let a=1;a<=t;a++){const e=left[a]+a-1-t;net+=e;P+=Math.max(0,e);}
  if(net)throw Error('degree balance at '+t);
  if(t>=12){
    const k=Math.max(3,Math.round((t-3)/4));
    const cut=right.slice(1,k+1).reduce((s,z,b)=>s+z-b-1,0);
    const L=((k-2)*(t-1)-k*(k+1)/2+3)/3-k*(k+1)/2;
    if(cut<L||P<cut)throw Error('cut at '+t);
  }
  if(t>=32&&(t&(t-1))===0)console.log(t,P);
}
```

## Stronger bound: the period-five wave is the unique cyclic extremizer

Write z_i=Z_s(i) and z′_i=Z_(s+1)(i). The exact slack in the local inequality is
```
z_(i−2) + z_i + z′_i − 1 = z_i(1−z_(i−1)) + 2 z_(i−2)z_(i−1)z_i.
```
On any row interval, a complete run of ℓ ones in z pays 1+2 max(0,ℓ−2) slack, at least ℓ/2, with equality only at ℓ=2. The same lower bound up to an additive 1 holds on a finite interval: every run starting in it pays according to the visible run length, and the initial truncated run pays at least 2 max(0,ℓ−2) before the missing boundary charge.

Apply this row estimate to D={(s,j): 3≤j≤k, j+1≤s≤t−1} from the triangular strip proof. Write Q for the strip zero count. The left side charge z_(j−2)+z_j+z′_j is at most 3Q, while the right side is at least |D|+Q/2−O(t): the cells in the strip but not D are just the first two columns and the final row, and there are at most t row-boundary charges. Consequently Q≥(2/5)|D|−O(t). In particular
```
S >= (2/5) k t − (7/10) k² − O(t).
```
Taking k nearest to 2t/7 proves **at least (2/35)t²−O(t) reversals** to any regular tournament. Taking k nearest to t/5 and applying the complementary sum-of-squares bound proves **at least (169/22500)t³−O(t²) missing directed triangles**.

The local 2/5 constant is best possible on periodic space-time cylinders. On a cycle in time, sum the slack identity over the entire cylinder: the left gives 3 times the zero count minus the cylinder size, and the right gives at least half the zero count. Thus average zero density is at least 2/5. Equality forces every nonzero z-run to be a pair in every row. A row z=0 would go next to z=1 everywhere, which has strict slack, and the all-ones z-row itself has strict slack for every width.

In an equality row, a pair starting at p in z places a forbidden triple at p+1,p+2,p+3 for z′: by the exact update, z′ vanishes precisely on the union of those triples. The distance from one old pair start to the next must then be 3 or 5, to leave no new run or one pair. If some distance is 3, two forbidden triples touch, creating a gap of at least 6 between consecutive new pairs. That violates the same rule on the next row. If all distances are 3, the next row is all zero, already excluded. Hence all distances are 5. Conversely the repeated 11000 in z advances by one phase each step and attains equality. In terms of the original bits this is exactly the repeated 11100 wave up to rotation, the same spatial necklace as in the [raw exceptional honeycomb classification](https://github.com/eliottcassidy2000/math/commit/e10ff79adfab2e57bdf463e828e1b0e27caa8412), now selected by minimum average zero density rather than by inverse multiplicity. It does not imply that the seed approaches this wave or that the tournament constant 2/35 is sharp.

Independent finite check: enumerating all periodic orbits on ring widths 1 through 14 found exactly one density-equality orbit at widths 5 and 10, and none at the other widths.

## Stability: above the minimum, all defects are accounted for locally

Use centered spatial coordinates for this section (the moving rim is a shear). For z the zero-indicator, the update is z′_i=1 XOR z_(i−1) XOR (z_i AND z_(i+1)). On a time-periodic cylinder of circumference n and period h let Z be the total number of z=1 cells. Write N010 and N111 for the total numbers of spatial centered triples 010 and 111 in z. There is an **exact** identity
```
5 Z − 2 n h = N010 + 3 N111.
```
To see it, double the slack summed over a row and subtract the number of ones in that row. A length-one run contributes 1, a length-two run contributes zero, and a longer run of length l contributes 3(l−2), three per contained 111. A homogeneous row obeys the same formula, including cyclic multiplicities at widths one and two. Sum over all rows and use the exact cyclic total of the left side of the slack identity.

A second local fact gives quantitative stability. Start from the nine bits centered at any site; the next two centered rows of the patch have widths seven and five. If there is no *fully visible* 010 or 111 on any of these three rows, the central five initial bits are a rotation of 11000. The entire verification is:
```js
const step = a => a.slice(1,-1).map((x,i)=>1^(a[i]^(x&a[i+2])));
const clean = a => a.every((x,i)=>i===0||i===a.length-1||!(x&&a[i-1]===a[i+1]));
const phases = new Set(Array.from({length:5},(_,p)=>
  Array.from({length:5},(_,i)=>+((i+p)%5<2)).join("")));
let count=0;
for(let w=0;w<512;w++){
  const a=Array.from({length:9},(_,i)=>(w>>i)&1), b=step(a), c=step(b);
  if(![a,b,c].every(clean))continue;
  if(!phases.has(a.slice(2,7).join("")))throw Error("non-wave window");
  count++;
}
if(count!==9)throw Error("patch count");
```
The centered patch inspects at most 7+5+3 defect positions. On a cylinder, every defect therefore witnesses at most 15 bad centers, including when positions repeat modulo the circumference. If the zero density is 2/5+δ, at most **75δ** of all centered length-five windows fail to be a local phase of the honeycomb. This is a statement about local windows, not a claim that the whole orbit is close to one fixed phase.

Distinct phases have distinct four-bit prefixes, so consecutive good windows must continue the same spatial phase. If 5 does not divide n, each row has a bad center, giving the strict gap δ≥1/(75n). The identity and the 75δ window bound also transfer to shift-invariant space-time probability measures by taking expectations, without ergodicity or independence.
