# The complete joint binary/ternary loss frontier for wired four-legs

In the [four-slot exact-cover wiring](https://github.com/eliottcassidy2000/math/blob/5cbcaf2950f17a524b1e9abe2c7fe60eab65669b/research/moonshine-wired-polarization-zero-loss-np-complete.md),
there are m rows of size four, 3q named element units incident to their
allowed triples, q universal unit fillers and m−q universal four-legs.
Fix the assignment of the element units. Write n_j for the number
of rows assigned j elements, put k=n_1+n_2+n_3 and e=k−q.
Then 3e=2n_1+n_2. Let M be the polarization multiplier, and write
(B,T)=(v_2(M),v_3(M)). No other primes occur.

**The complete undominated set** is
```
(B,T) = (e+u,e−u),
max(0,2e−n_1−n_2) ≤ u ≤ min(e,n_1), u integral.
```
In particular, after allowing the element assignment to vary, the
minimum of B+T is exactly 2(τ−q), where τ is the minimum cover size.
This is about the finite formal tensor objective, not about the
complexity of a moonshine proof.

## Proof

A four-leg's occupancy partition and valuation pair are
```
4          (0,0)
3+1        (2,0)
2+2        (1,1)
2+1+1      (2,1)
1+1+1+1    (3,1)
```
If z four-legs split, the m−q−z unsplit legs occupy that many
element-empty rows, so z≥e. Each split costs at least two in B+T.
Moreover B≥e, and B≥n_1: before the q fillers, the sum of binary
digit counts of the row capacities is m+n_1, one filler can lower
it by at most one, and splitting a row into separate leg entries
cannot decrease its digit count. Subtracting m−q for the full
columns gives the bound. This is the familiar
[binary marginal](https://github.com/eliottcassidy2000/math/blob/d8d76d2d457143f67f7fc6f347da08f98a83f49a/research/erdos-moonshine-wired-four-leg-exact-loss-cover-profile.md).

For the other prime, exactly z−T split legs have profile 3+1.
Each requires a distinct row with at most one element. Apart from
the n_1 one-element rows only the z−e unused empty rows can serve.
Thus T≥e−n_1, in addition to T≥0. All feasible pairs therefore obey
```
B+T ≥ 2e,   B ≥ max(e,n_1),   T ≥ max(0,e−n_1).
```
Because 2e−n_1−n_2=n_1−e, an integer pair satisfying these
bounds dominates some point on the stated segment.

To attain each segment point, fill all m−k element-empty rows with
unsplit legs. Use u distinct capacity-three occupied rows to
supply the threes of u separate 3+1 columns. Use 2(e−u) distinct
other rows of capacity at least two to supply the halves of the
remaining e−u columns: enough such rows exist by the lower bound
on u. After these choices, total remaining capacity is q+u, and
none lies in the u already filled capacity-three rows. Allocate any u
remaining slots to the unit parts of the 3+1 columns. Those slots
cannot be in the same row as their own three. The remaining q slots
are exactly the universal fillers. This gives (e+u,e−u). The segment
is nonempty since e≤n_1+n_2 and 2e≤2n_1+n_2. Varying the assignments,
a minimum cover can host all elements and cannot leave any of its
rows unused. Thus the smallest e is τ−q, as claimed.

## The gcd and the first attainable multiplier can differ

Take the four triples {a,b,c_i}, i=1,…,4. This is the four-page
triangle-book incidence pattern, reused as an allowed-pairs board,
not as an extremal graph conclusion. Here q=2 and both named spine
elements are assigned either to the same page or to different pages.
The first gives (n_1,n_2,n_3)=(3,0,1); the second (2,2,0).
Their union has exact frontier (2,2),(3,1),(4,0).
Consequently gcd of all attainable multipliers is 4 and no single
read attains it: the three frontier multipliers are 36, 24, 16.
This makes the obstruction explicit on the same board and with
fixed margins, without stitching together different prime-power boards.

The shared mechanism with the [one-cycle prime-tradeoff example](https://github.com/eliottcassidy2000/math/blob/b15dbda9c0c973d4e11cac8283561dd36dfd42b9/research/moonshine-wired-single-cycle-arbitrary-valuation-walk.md)
is that one physical allocation must serve both primes. Here the
small factorial makes the entire tradeoff rigid, in contrast to
arbitrary valuation walks with larger primes. The
[block-cut seam formula](https://github.com/eliottcassidy2000/abstract-structures/blob/5ef261785c4d1b94020c18d15cc3cd5dce0e999a/research/moonshine-wired-polarization-block-cut-exact-seam.md)
adds a fixed pair across articulation legs; in a decomposition
with independent blocks, combine their full valuation sets by
addition before taking their Pareto frontier. Coordinatewise minima
alone do not carry the necessary information.

## Replay

Exhaustively compares the complete frontier against all legal filler
profiles and four-column allocations for 176 load profiles on up to
eight rows. The search uses sorted residual capacities only after the
fillers have been allocated, since all remaining legs are universal.

```js
const memo=new Map([["",[[0,0]]]]);
const pareto=P=>[...new Map(P.map(x=>[x.join(","),x])).values()].filter((x,i,A)=>!A.some(y=>y!==x&&y[0]<=x[0]&&y[1]<=x[1])).sort((x,y)=>x[0]-y[0]);
const fact=[1,1,2,6,24];
function blocks(v){
 v=v.filter(Boolean).sort();const k=v.join("");if(memo.has(k))return memo.get(k);
 const P=[],r=v.slice(); function add(i,s,w){
  if(i===v.length){if(!s){let z=24/w,b=0,c=0;while(z%2===0){b++;z/=2;}while(z%3===0){c++;z/=3;}
    for(const [u,t] of blocks(r))P.push([u+b,t+c]);}return;}
  for(let x=0;x<=Math.min(v[i],s);x++){r[i]=v[i]-x;add(i+1,s-x,w*fact[x]);}
 } add(0,4,1);const out=pareto(P);memo.set(k,out);return out;
}
let checks=0;
for(let m=1;m<=8;m++)for(let n1=0;n1<=m;n1++)for(let n2=0;n2<=m-n1;n2++)
for(let n3=0;n3<=m-n1-n2;n3++){
 const N=n1+2*n2+3*n3;if(N%3)continue;const q=N/3,e=n1+n2+n3-q;
 const v=[...Array(m-n1-n2-n3).fill(4),...Array(n1).fill(3),...Array(n2).fill(2),...Array(n3).fill(1)],r=[];
 const P=[];function fills(i,s){if(i===m){if(!s)P.push(...blocks(r));return;}
 for(let f=0;f<=Math.min(v[i],s);f++){r[i]=v[i]-f;fills(i+1,s-f);}}
 fills(0,q);const pred=[];
 for(let u=Math.max(0,2*e-n1-n2);u<=Math.min(e,n1);u++)pred.push([e+u,e-u]);
 if(JSON.stringify(pareto(P))!==JSON.stringify(pred))throw Error(JSON.stringify({m,n1,n2,n3,pred,got:pareto(P)}));
 checks++;
}
console.log(checks);
```
