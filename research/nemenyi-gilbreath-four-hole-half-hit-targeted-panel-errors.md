# Half-hit targeted panels need nine reports to correct one bad report

The [unrestricted unequal-hit design](https://github.com/eliottcassidy2000/math/blob/eda1e0ac3644d5277f6f0381eaf3b6cdd79d01bb/research/lagrange-gilbreath-ballot-panels-sharp-errors-and-erasures.md) recovers any four-hole early law despite one arbitrary wrong panel using eight panels and eleven steps. Impose instead the hardware rule: every step targets exactly one name, with hit probability 1/2, and each panel has at most two steps. Allow a target to be repeated, and allow repeated full panels. The exact minimum jumps to **nine reports**. Among nine-report banks, the least work is **14 steps**, attained by six banks (one for each omitted pair), for example
```
1, 2, 3, 4, 12, 13, 14, 23, 24.
```
Both the report and work claims refer to these specific targeting and depth restrictions. They do not rule out another budget using longer panels, variable hit rates, or arbitrary unequal hit vectors.

## Finite rank certificate

There are 15 possible panel types: the unthinned count, four singletons, four double hits to the same target, and six distinct pairs. At layer k a row has entries 2^(−|A∩S|), counting repetitions in the target list A. Multiply by 4 to get integer entries in {1,2,4}. A bank corrects one wrong panel exactly when every two-deletion remainder has full column rank on every nonconstant inclusion layer. Necessity follows by perturbing an interior input law in one deficient layer and splitting the two differing reports between two adversarial scenarios; sufficiency follows from the minimum distance of these full-law transcripts. Repeated reports have identical rows.

The lower bound of eight reports comes from the six-dimensional middle layer. To check eight and nine exactly, a panel type may occur at most n−7 times in an n-report bank: otherwise choose the n−2 survivors to include as many copies of that type as possible. At most n−c−1 types remain when the type has c≤n−2 copies; if c>n−2 the survivors can all be identical. In either case fewer than six distinct rows remain. This gives multiplicity cap one at eight and two at nine. The replay checks all multisets under these caps and finds no eight-report bank. For every nontrivial layer, an integer minor is at most (4√6)^6=884,736 in absolute value by Hadamard's bound, so ranks of the rescaled matrices modulo 1,000,003 are exact over the rationals. The same test certifies all two-deletion remainders of the displayed bank.

## Standalone replay

```js
const P=1000003;
function rank(rows,d){
 const A=rows.map(r=>r.slice()),n=A.length;let k=0;
 for(let j=0;j<d;j++){
  let i=k;while(i<n&&!A[i][j])i++;if(i===n)continue;
  [A[k],A[i]]=[A[i],A[k]];let a=A[k][j];
  for(let t=k+1;t<n;t++){let b=A[t][j];if(b)for(let u=j;u<d;u++)A[t][u]=(A[t][u]*a-A[k][u]*b)%P;}
  k++;
 }return k;
}
function* comb(n,k,a=[],i=0){if(!k){yield a;return;}for(;i<=n-k;i++)yield*comb(n,k-1,[...a,i],i+1);}
const T=[[],...Array.from({length:4},(_,i)=>[i]),...Array.from({length:4},(_,i)=>[i,i]),...[...comb(4,2)]];
const N=T.length,pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const R=Array.from({length:5},(_,k)=>T.map(A=>Array.from({length:16},(_,s)=>s).filter(s=>pc(s)===k).map(s=>4>>A.filter(a=>s>>a&1).length)));

const cache=new Int8Array(1<<N);
function full(mask){
 if(pc(mask)<6)return false;
 if(cache[mask])return cache[mask]===1;
 for(let k=1;k<=4;k++){
  const rows=R[k].filter((_,i)=>mask>>i&1);
  if(rank(rows,rows[0].length)<rows[0].length){cache[mask]=-1;return false;}
 }cache[mask]=1;return true;
}
function survive(C){
 let mask=C.reduce((s,j)=>s|1<<j,0),dup=0;
 for(let i=1;i<C.length;i++)if(C[i]===C[i-1])dup|=1<<C[i];
 for(let i=0;i<C.length;i++)for(let j=0;j<i;j++){
  let m=mask;if(C[i]===C[j])m^=1<<C[i];
  else {if(!(dup>>C[i]&1))m^=1<<C[i];if(!(dup>>C[j]&1))m^=1<<C[j];}
  if(!full(m))return false;
 }return true;
}
const out=[];
for(let n=8;n<=10;n++){
 const maxCopies=n-7,E={};let best=Infinity,witness;
 function go(C,i,rep,w){
  if(C.length===n){if(w>best||!survive(C))return;if(w<best){best=w;witness=C.slice();}E[w]=(E[w]??0)+1;return;}
  for(let j=i;j<N;j++){if(j===i&&rep===maxCopies)continue;const W=w+T[j].length;if(W>best)continue;go([...C,j],j,j===i?rep+1:1,W);}
 }
 go([],0,0,0);
 out.push({n,best,count:E[best]||0,witness:witness?.map(j=>T[j].map(i=>i+1).join("")||"∅")});
 if(witness)break;
}
console.log(out);
if(out[0].best!==Infinity||out[1].best!==14||out[1].count!==6) throw Error("census");
```

These are exact synthetic pooled-law experiments, not actual equal-hit prime wheels or prime-frequency estimates.
