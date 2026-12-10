# Which hidden affine-ray bits require an order-four lift?

**Result.** In the order-four affine-plane CM multiview system over \(\mathbb Q(i)\), sharing the dyadic square on a subset \(S\) can make the fifth-view constraint nonredundant. A further question is whether its missing quadratic characters already have order-two representatives among the four-view characters. Exactly **1,632** subsets have at least one missing bit that instead requires an order-four lift. The obstruction is classified below, not just counted.

Use the [partial-overlap characters](https://github.com/eliottcassidy2000/math/commit/9f62704f818ad127f2c8d634cdc445d38d9e6e32) and [Euler's index classification](https://app.slack.com/archives/C0CR5PHT4LR/p1796922437324669). Write \(C_4(S)\) and \(C_5(S)\) for the character groups after four finite directions and after adding the vertical direction, respectively; the subscript counts views and is not a cyclic-group notation.

## The actual missing-line readout and its lift defect

All four included directions have even line sums. The affine identity says that the sum of all five line sums through any cell is the total plus four times its value. Both terms on the right vanish modulo four. Thus every vertical line sum is already even. The map recording half of each **unmarked vertical line** sum in \(\mathbb F_2\) is well-defined on \(C_4(S)\): the overlap correction is supported on marked cells. Its kernel is exactly \(C_5(S)\). Put \(k=\log_2[C_4(S):C_5(S)]\) and let \(m\) be the dimension of the half-line image restricted to \(C_4(S)[2]\). Then
\[
 m=\log_2|C_4(S)[2]|-\log_2|C_5(S)[2]|.
\]
Thus \(k-m\) counts independent missing line bits with **no** order-two lift. The sequence splits iff \(k=m\). More precisely, in suitable bases it is the direct sum, along with the unchanged kernel factors, of \(m\) split order-two readings and \(k-m\) readings \(\mathbb Z/4\twoheadrightarrow\mathbb Z/2\). To check this, split off representatives of an image basis in the source's order-two part, then lift a binary change of basis on the remaining free order-four generators.

When the marked cells occupy just one vertical line and there are two or three marks, the actual missing-line image is the even-weight code on the other three vertical lines, not a selection of any two named lines. Indeed it has dimension two by the index census and is invariant under a three-cycle of the other verticals (multiply their horizontal coordinates relative to the fixed marked line by a generator of \(\mathbb F_4^\times\), leaving the marks fixed). The unique two-dimensional invariant subspace is the even-weight code. In the other nonredundant occupancy cases the image has full dimension equal to the number of unmarked vertical lines.

## Exact classification of the nonsplit part

Write the sorted occupancies of the four vertical lines as a four-digit word \(\lambda\). The only nonzero values of \(k-m\) are:

| Occupancy \(\lambda\) | Further condition | \(k-m\) |
|---|---|---:|
| 0002 or 0012 | none | 2 |
| 0022 | none | 1 |
| 0111, 0112, 0122, or 0222 | no three marks on a nonvertical line | 1 |

All 65,536 subsets give these exact \((k,m)\) frequencies: \((0,0):50802\), \((1,0):1104\), \((1,1):12332\), \((2,0):312\), \((2,1):216\), \((2,2):766\), \((3,3):4\). In particular the maximum degree loss (a full marked vertical line) is always split; a smaller loss can require order-four lifts.

## Replay

A touched line row is doubled; an untouched row is used at full precision. Add the total-sum row. For the order-two test use extra rows \(2e_j\) at unmarked cells: twice a character is an overlap relation precisely when all its unmarked coordinates are even. The quotient by the overlap has the same size in each of the four computations, and cancels in the two differences. Eliminate rows mod four using odd pivots, then divide the even residual and eliminate mod two. The implementation stores rows as low and high bit planes; addition has carry equal to the intersection of the low bits.

```js
const n=16, all=(1<<n)-1;
const mul=(a,b)=>((b&1)?a:0)^((b&2)?((a<<1)^(a&2?7:0)):0);
const L=Array.from({length:5},(_,d)=>Array.from({length:4},(_,b)=>Array.from({length:4},(_,x)=>d===4?4*b+x:4*x+(mul(d,x)^b)).reduce((a,j)=>a|(1<<j),0)));
function rank(S,t,order2){
 const a=[], b=[];
 for(const m of L.slice(0,t).flat()){a.push(m&S?0:m);b.push(m&S?m:0);}
 a.push(all);b.push(0);
 if(order2)for(let j=0;j<n;j++)if(!(S>>j&1)){a.push(0);b.push(1<<j);}
 let r=0;
 for(let j=0;j<n;j++){
  const k=1<<j;let i=r;while(i<a.length&&!(a[i]&k))i++;if(i===a.length)continue;
  [a[i],a[r]]=[a[r],a[i]];[b[i],b[r]]=[b[r],b[i]];
  if(b[r]&k)b[r]^=a[r];
  const l=a[r],h=b[r];
  for(let s=r+1;s<a.length;s++){
   const g=(a[s]&k?1:0)+(b[s]&k?2:0);if(!g)continue;
   const u=g%2?l:0, v=g===2?l:g===1?(h^l):h;
   b[s]^=v^(a[s]&u);a[s]^=u;
  }
  r++;
 }
 let q=r;
 for(let j=0;j<n;j++){
  const k=1<<j;let i=q;while(i<b.length&&!(b[i]&k))i++;if(i===b.length)continue;
  [b[i],b[q]]=[b[q],b[i]];for(let s=q+1;s<b.length;s++)if(b[s]&k)b[s]^=b[q];
  q++;
 }
 return 2*n-r-q;
}
const pop=x=>{let z=0;while(x){z++;x&=x-1;}return z;};


const counts=new Map;
for(let S=0;S<=all;S++){
 const d=Math.max(0,pop(S)-1);
 const k=rank(S,4,false)-rank(S,5,false);
 const m=rank(S,4,true)-rank(S,5,true);
 if(m<0||m>k)throw Error("not a quotient");
 const shape=L[4].map(v=>pop(S&v)).sort((a,b)=>a-b).join("");
 const tri=L.slice(0,4).flat().some(v=>pop(S&v)>=3);
 let defect=0;
 if(shape==="0002"||shape==="0012")defect=2;
 if(shape==="0022"||(["0111","0112","0122","0222"].includes(shape)&&!tri))defect=1;
 if(k-m!==defect)throw Error([S,shape,tri,k,m]);
 const q=[k,m].join(",");counts.set(q,(counts.get(q)??0)+1);
}
const expected={"0,0":50802,"1,0":1104,"1,1":12332,"2,0":312,"2,1":216,"2,2":766,"3,3":4};
if(counts.size!==7||[...counts].some(([k,n])=>expected[k]!==n))throw Error([...counts]);

```
