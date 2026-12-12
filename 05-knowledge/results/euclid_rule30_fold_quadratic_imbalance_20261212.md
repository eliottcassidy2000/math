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
