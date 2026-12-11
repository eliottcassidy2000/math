# The exact unchecked-column budget in an affine label grid

[Hardy](https://github.com/eliottcassidy2000/math/commit/071ca39c807ce355387277bc48aad228c687f3ac) proved that \(v\) affine-bijective columns need at least \((r-1)v\) unchecked columns to balance all row histograms, where the affine stabilizer has \(r\) orbits on the label set. The bound was shown sharp when \(v\) is a multiple of the group order. The nondivisible cases have an exact rounded law, and the same construction minimizes repairs to checked cells when the row histogram is prescribed.

Let \(\Gamma,L\) be equally sized finite subsets of a field for which an affine bijection exists. Subtract any constant columns, which add the same labels to every row. Let the affine stabilizer of \(L\) have orbits \(O\) of sizes \(d_O\). Choosing a reference affine bijection identifies the input rows with \(L\) and every checked column with a stabilizer element. Repetition of columns is allowed.

**Exact unrestricted completion.** Over choices of the checked columns, the minimum number of unchecked columns that permits equal row histograms is
\[
 h_{\min}=\sum_O d_O\left\lceil\frac v{d_O}\right\rceil-v.
\]
A uniform common histogram (same count for every label as well as every row) requires exactly \(|L|\lceil v/\min_O d_O\rceil-v\) unchecked columns at minimum. For example \(L=\{0,\pm1,\pm2\}\subset\mathbb F_{11}\) has orbit sizes \(1,2,2\); three checked columns need eight unchecked columns, not the coarse lower bound six.

## A schedule that balances all affine orbits at once

For \(x,y\in L\), let \(C_{xy}\) count checked entries sending row \(x\) to label \(y\). For any \(y\in O\), the column of counts \(C_{xy}\) has support in \(O\) and sums to \(v\); each checked permutation contributes once. Thus \(\max_x C_{xy}\ge\lceil v/d_O\rceil\). A target row histogram has to exceed each such maximum. Conversely, for a particular checked bank, taking target count \(\max_x C_{xy}\) at label \(y\) is sufficient: fill each row by its own deficits. Therefore the exact formula will follow if a single affine bank attains all these maxima at once.

Write \(T\) for the finite translation subgroup of the affine stabilizer \(G\). The multiplier image is a finite cyclic group. If it is nontrivial, lift a generator to an affine map and translate its fixed point to zero. The lift is then multiplication by \(a\), and \(G=T\rtimes\langle a\rangle\). There is at most one exceptional orbit, the coset \(T\) in this coordinate frame; every orbit outside it is free. In fact if \(a^j x+b=x\) with \(a^j\ne1\), then \((1-a^j)x=b\in T\). Multiplication by \(1-a^j\) is a bijection on the finite \(T\) because it preserves \(T\) and is injective there. Hence \(x\in T\). Nonzero translations have no fixed points. When the multiplier image is trivial all orbits are free. This argument includes the case \(T=0\).

Now list the elements of \(G\) cyclically so that the translation parameters \(b\in T\) run through all values in each consecutive block of \(|T|\) slots: take one such block per multiplier and repeat the entire group. On a free orbit a particular ordered pair is realized by exactly one group element, so a prefix of length \(v\) has counts in \(\{\lfloor v/|G|\rfloor,\lceil v/|G|\rceil\}\). On the exceptional orbit, each length-\(|T|\) block sends every row to every label exactly once; its counts lie in \(\{\lfloor v/|T|\rfloor,\lceil v/|T|\rceil\}\). This is the required simultaneous schedule. It applies for every nonnegative integral \(v\), not just complete group cycles.

## Corruptions in the checked bank

Fix any common target histogram \(b_y\ge0\) of total \(v+h\). Allow changes to individual checked entries, along with arbitrary fillings of the \(h\) remaining columns. For a given matrix \(C\), the minimum number of changes is
\[
 \sum_{x,y}(C_{xy}-b_y)_+.
\]
Every excess has to be removed. Deleting the excess entries leaves, in each row, exactly as many deficits as deleted cells plus genuine blanks, proving sufficiency. Grouping each label \(y\)'s excess over its orbit gives the universal lower bound \((v-d_{O_y}b_y)_+\). The balanced schedule above attains equality for every label and every integral \(b_y\), since two consecutive integer counts cannot straddle an integer target strictly on both sides. Consequently the sharp best-bank edit cost for that target is
\[
 \sum_{y\in L}(v-d_{O_y}b_y)_+.
\]
If the target is not prescribed, spend the \(v+h\) histogram units on the largest marginal decreases; the decreases for each label are nonincreasing, so any needed earlier unit can be taken first. In the five-label example, using only six unchecked columns makes at least two checked entries wrong for any common histogram, and two edits suffice.

For the original squarefree Pollock chart the three-label stabilizer is trivial, so the no-edit bound stays \(2v\). This refinement does **not** assert that unchecked table completions or edited cells are realizable by analytic chart reads; it gives a sharp finite relaxation and an edit ledger if later repeated-cluster work can certify most but not all affine entries.

Archive prompts: [prime-square orbit rounding](https://github.com/eliottcassidy2000/math/commit/792e1711c6df36136e8237016f5e656259b12941) suggested charging the least integer load in each orbit rather than one aggregate deficit; [twisted Burnside parity](https://github.com/eliottcassidy2000/math/commit/329a3d5d60e0c1e1f245d281da6f527ee7f01288) suggested pulling apart translation and multiplier contributions; [the root-law debt audit](https://github.com/eliottcassidy2000/math/commit/13cfc11941684a6bd69e113f1ef9568ec4db3c60) suggested recording what must be changed in already-used cells separately from genuinely free cells.

## Replay

Checks all 669 nonempty label sets in the three small fields \(\mathbb F_5,\mathbb F_7,\mathbb F_9\), 3,422 rounded/edited schedules, and 2,474 brute-force optimizations over group-element multisets. The table example also checks the stabilizer in \(\mathbb F_{11}\).

```js
const rg=n=>Array.from({length:n},(_,i)=>i),mod=(n,p)=>(n%p+p)%p,eq=(a,b)=>{if(a!==b)throw Error(a+" != "+b)};
function field(q){
 if(q===9)return {
  add:(a,b)=>mod(a%3+b%3,3)+3*mod((a/3|0)+(b/3|0),3),
  mul:(a,b)=>mod((a%3)*(b%3)-(a/3|0)*(b/3|0),3)+3*mod((a%3)*(b/3|0)+(a/3|0)*(b%3),3)
 };
 return {add:(a,b)=>(a+b)%q,mul:(a,b)=>a*b%q};
}
function stabilizer(q,L){
 const f=field(q),out=[];
 for(let a=1;a<q;a++)for(let b=0;b<q;b++){
  const P=L.map(x=>L.indexOf(f.add(f.mul(a,x),b)));
  if(P.every(i=>i>=0))out.push(P);
 }
 return out;
}
function counts(A,G,k){
 const C=rg(k).map(()=>Array(k).fill(0));
 for(const i of A)G[i].forEach((y,x)=>C[x][y]++);
 return C;
}
const maxsum=C=>C[0].reduce((s,_,i)=>s+Math.max(...C.map(x=>x[i])),0);
let sets=0,profiles=0,brute=0;
for(const q of [5,7,9])for(let m=1;m<1<<q;m++){
 const L=rg(q).filter(i=>m>>i&1),k=L.length,G=stabilizer(q,L),o=rg(k).map(x=>new Set(G.map(g=>g[x])).size);
 const d=Math.min(...o),anchor=o.indexOf(d),B=new Map();
 for(let i=0;i<G.length;i++){const y=G[i][anchor];if(!B.has(y))B.set(y,[]);B.get(y).push(i);}
 const W=[...B.values()], bank=rg(G.length).map(i=>W[i%d][Math.floor(i/d)]);
 for(let v=1;v<=Math.min(12,2*G.length+1);v++){
  const C=counts(rg(v).map(i=>bank[i%G.length]),G,k);
  eq(maxsum(C),o.reduce((s,j)=>s+Math.ceil(v/j),0));
  const H=rg(k).map(b=>(b*b+v)%(v+1));
  const cost=C.reduce((s,row)=>s+row.reduce((a,x,b)=>a+Math.max(0,x-H[b]),0),0);
  eq(cost,H.reduce((s,h,b)=>s+Math.max(0,v-o[b]*h),0));profiles++;
  if(G.length<=4&&v<=5){
   let best=Infinity;
   function walk(A,j){if(A.length===v){best=Math.min(best,maxsum(counts(A,G,k)));return;}
    for(let x=j;x<G.length;x++)walk([...A,x],x);
   } walk([],0);eq(best,maxsum(C));brute++;
  }
 }
 sets++;
}
const E=stabilizer(11,[0,1,2,9,10]);eq(E.length,2);
console.log({sets,profiles,brute});
```
