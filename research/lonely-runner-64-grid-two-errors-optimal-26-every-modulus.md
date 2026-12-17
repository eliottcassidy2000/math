# Twenty-six physical reads correct two wrong counts over every modulus

On the 64-grid, the fixed physical continuation budget for two wrong reports is exactly **26** when the bank must recover an arbitrary sixteen-coordinate state over every modulus. The same bank works over Z and tolerates four flagged erasures. No cell is reread, and every read uses at most three guards.

Take [the almost-universal 26-read bank](https://github.com/eliottcassidy2000/math/blob/ff9b3bd1842162ac0cc2afc1dc92c171a35bb866/research/lonely-runner-64-grid-two-errors-26-integers-except-ternary.md). Replace its zero-based row **4**, the singleton with odd part **25**, by the physical pair with odd parts **11,19**. Everything else stays unchanged. Of the 14,950 four-row deletions, every survivor now has an integer left inverse.

## What the new row repairs

In the old systematic coordinates the new physical row has coefficients

    0,0,−1,0,−1,2,0,−2,2,0,0,1,0,0,1,−1.

It sees the old ternary collision e_6−e_7 with value 2 while the removed identity row did not see it. Its coefficient at position 4 is −1, so replacing the fourth-index identity read still leaves a unimodular basis of sixteen physical reads. The checks below then certify that the substitution introduces no new failure at any other prime. Checking the old collision alone would not imply this.

In the new basis, any four-row deletion that removes k identity reads leaves a k-column problem on the surviving extra rows. Taking the gcd of its maximal minors certifies an integer left inverse, not merely uniqueness over Q. There are 14,740 such nontrivial tests and 210 cases retaining the full basis. Two states compatible with the same observed data under two wrong reports each would agree outside at most four rows; these left inverses prohibit that over any modulus.

Over F_2 a working bank is a dimension-16 binary linear code of distance at least five. The [length-25 linear-code exclusion](https://doi.org/10.1109/TIT.1987.1057263), applied as in the [earlier 27-read upper bound](https://github.com/eliottcassidy2000/math/blob/99474162d466e9ce3c970bef4ad0caba6e011231/research/lonely-runner-64-grid-two-error-universal-physical-reads.md), gives the matching lower bound. Integer-only recovery need not satisfy a binary lower bound; optimality here is for the universal-modulus design.

## Independent exact check

```js
const B=[[],[1,3,5],[5],[1,5],[11,19],[1,25],[61],[1,61],[3,5],[1,49],[53],[1,53],[9],[1,9],[45],[1,45]];
const L=[[17,21,23],[17,21,31],[7,13,15],[3,17,21],[15,23,27],[7,9],[7,13,23],[21,27,31],[17,25,31],[5,21,25]];
function physical(g){return Array.from({length:16},(_,i)=>g.every(u=>{
 const r=u*(2*i+1)%64;return r>16&&r<48;
})?1:0);}
if(new Set([...B,...L].map(g=>physical(g).join(""))).size!==26)throw Error("physical rows");
const Z=B.map((b,i)=>[...physical(b),...B.map((_,j)=>+(i===j))]);
for(let j=0;j<16;j++){
 let k=j;while(k<16&&Math.abs(Z[k][j])!==1)k++;
 if(k===16)throw Error("unit pivot");
 [Z[j],Z[k]]=[Z[k],Z[j]];
 if(Z[j][j]<0)Z[j]=Z[j].map(x=>-x);
 for(let i=0;i<16;i++)if(i!==j){const u=Z[i][j];Z[i]=Z[i].map((x,t)=>x-u*Z[j][t]);}
}
const E=L.map(g=>{const w=physical(g);return B.map((_,j)=>w.reduce((z,x,i)=>z+x*Z[i][j+16],0));});
if(E.flat().some(x=>Math.abs(x)>41))throw Error("coefficient bound");
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function det(A){return A.length?A[0].reduce((s,x,j)=>s+(j%2?-x:x)*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0):1;}
function subsets(n,k){const a=[];for(let m=0;m<(1<<n);m++){let e=[];for(let i=0;i<n;i++)if(m>>i&1)e.push(i);if(e.length===k)a.push([m,e]);}return a;}
let tests=0;
for(let k=0;k<=4;k++){
 const R=subsets(10,k),D=subsets(10,4-k);
 for(const [,I] of subsets(16,k)){
  const v=R.map(([m,J])=>[m,det(J.map(j=>I.map(i=>E[j][i])))]);
  for(const [d] of D){
   let g=0;
   for(const [m,x] of v){if(!(m&d))g=gcd(g,x);if(g===1)break;}
   if(g!==1)throw Error(JSON.stringify({I,d,g}));
   tests++;
  }
 }
}
if(tests!==14950)throw Error("test count");
```

The exact gcd tests, not the heuristic that found the replacement, certify all arithmetic precisions. The theorem is for the named 64-grid tensor, not a bound on required denominators for the Lonely Runner conjecture.

## The one-row repair is unique in the full physical closure

The earlier bank has 75 nonzero binary words of Hamming weight five. When deleting row i, every weight-five word that was one at i must read one on the replacement row. This condition is also sufficient to preserve binary distance five, since deleting one row cannot take a heavier word below five. Testing all 353 distinct nonzero physical intersections (including all higher degrees) leaves just one unused replacement across the 26 positions: (11,19) for singleton 25. So the repair is forced in the one-swap neighborhood even before looking at the ternary witness.

```js
const old=[[],[1,3,5],[5],[1,5],[25],[1,25],[61],[1,61],[3,5],[1,49],[53],[1,53],[9],[1,9],[45],[1,45],[17,21,23],[17,21,31],[7,13,15],[3,17,21],[15,23,27],[7,9],[7,13,23],[21,27,31],[17,25,31],[5,21,25]];
const bit=R=>R.reduce((s,b,i)=>s+(b<<i),0),V=old.map(x=>bit(row(x)));
function row(L){return Array.from({length:16},(_,i)=>+(L.every(u=>{const r=u*(2*i+1)%64;return r>16&&r<48;})));}
const U=Array.from({length:16},(_,i)=>2*i+1), tags=[[],[1],[5],[1,5],[25],[1,25],[61],[1,61],[49],[1,49],[53],[1,53],[9],[1,9],[45],[1,45]];
const reps=new Map([[65535,[]]]);
for(const u of U){const Q=[...reps];const R=bit(row([u]));for(const [m,L] of Q)if((m&R)&&!reps.has(m&R))reps.set(m&R,[...L,u]);}
const A=[...reps].filter(([m])=>!V.includes(m));
const par=new Uint8Array(65536);for(let i=1;i<65536;i++)par[i]=par[i>>1]^(i&1);
const T=[[],[],[],[],[],[],[],[]];
for(let x=1;x<65536;x++){let y=0,k=0;for(let i=0;i<V.length;i++)if(par[x&V[i]]){y|=1<<i;k++;}if(k<8)T[k].push([x,y]);}
const ans=[];
for(let i=0;i<26;i++){const xs=T[5].filter(([x,s])=>s>>i&1);for(const [z,L] of A)if(xs.every(([x])=>par[x&z]))ans.push([i,L]);}
if(A.length!==327||T[5].length!==75||JSON.stringify(ans)!=="[[4,[11,19]]]")throw Error("swap census");
```
