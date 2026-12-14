# Anchored capacities of the Erdős–Straus divisor graph

**PROVED row certificate, not a proof of Erdős #242.** A count of divisor residues can certify a row even when it is *below* the exact unanchored complement-fold capacity. Retain the locations of a few known divisors and their complementary divisors; the exact capacity conditioned on those locations is computable by a path recurrence with at most four vertices per layer. This strictly strengthens the complement-fold occupancy test, not the full divisor-residue edge test.

The starting point is [the exact two-move Cayley graph](https://github.com/eliottcassidy2000/math/commit/6284b3363e86c28df8ebc5855b882a4ea58146a1), [the unanchored closed-form capacity](https://github.com/eliottcassidy2000/math/commit/a1f17cd452d698b1acd0c35faaeec117af0eb0af), and the [cross-fold seam archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md). The transfer is that a named vertex is enforced before passing through the fold, rather than remembered as one unit of occupancy.

## Row certificate and exact recurrence

Fix an odd prime \(p\), \(p/4<x\le3p/4\), \(a=4x-p>1\), and \(D=\{d\bmod a:d\mid x\}\). The Cayley edges multiply by \(-1\) or \(-p\) (and their inverses), possibly making loops. The row is soluble iff \(D\) contains an edge. Complementation \(\tau(u)=x/u\) fixes \(D\) setwise. Take any \(\tau\)-fixed coset \(C=cH\) of \(H=\langle-1,p\rangle\); fix a known anchor set \(A\subseteq D\cap C\) and add its complementary vertices. Define \(\alpha(C;A)\) as the maximum size of a \(\tau\)-invariant independent set containing \(A\), with value \(-1\) if none exists. Then \(|D\cap C|>\alpha(C;A)\) certifies the row. An edge inside \(A\) needs no capacity bound.

Coordinates on \(C\) give a two-sheet cycle with \(t\) indices, as follows.

- If \(-1\notin\langle p\rangle\), take \(t=\operatorname{ord}_a(p)\), write \(\tau(i,b)=(k-i,b+\epsilon)\) in \(\mathbb Z_t\times \mathbb Z_2\), and the edges go to \((i+j,1-b)\) for \(j=-1,0,1\).
- If \(-1\in\langle p\rangle\), take \(2t=\operatorname{ord}_a(p)\), use the exponent \(u\in\mathbb Z_{2t}\), and use \(i=u\bmod t\) as cycle index. The two edges have strides \(t,t+1\) (and inverses) and \(\tau(u)=k-u\). In particular the projected reflection is again \(i\mapsto k-i\).

Give index \(i\) the layer number \(\lfloor \operatorname{dist}_{\mathbb Z_{2t}}(2i,k)/2\rfloor\), where cyclic distance is the shorter of the two arc lengths. Each layer contains at most two cycle indices: the distances all have one parity, and at each possible distance there are at most two choices for \(2i\). Every \(\tau\)-orbit lies in one layer, and an edge crosses at most one layer, since the projected span is at most one cycle edge. The layer numbers have no gaps: when indices traverse the cycle the layer changes by at most one. This leaves at most four vertices per layer.

In each layer keep all independent subsets that contain its required anchors and are invariant under \(\tau\) within that layer. Use the size as weight, and allow a transition exactly when the two consecutive subsets have independent union. Maximize total weight along this path. A global candidate restricts to an allowed path, and conversely all possible forbidden edges and failed invariances are checked by the path. This proves exactness and gives linear time in \(|C|\) once the coordinate order is supplied, using at most 16 subsets per layer and bounded transition work. Retaining only the previous layer uses constant recurrence memory, excluding input/coordinate storage. The same recurrence allows certified forbidden vertices as an extra local constraint.

**Simple structural consequence.** If \(-1\notin\langle p\rangle\) and \(\tau\) preserves the sheets, an invariant independent set using both sheets has size at most \(t-2\). Indeed if its first-sheet indices are a nonempty set \(S\), its second-sheet indices must avoid \(S+\{-1,0,1\}\). A nonempty second sheet forces that neighborhood not to fill the cycle; then it has at least \(|S|+2\) elements (fill the end of each complementary run from both ends). The unanchored maximum \(t\) is achieved by a single sheet. Merely naming anchors on both sheets therefore lowers the capacity by at least two, without checking any edge beyond the anchors. This does not depend on a noisy read or probabilistic model.

## Strict arithmetic example

At \(p=37,x=12,a=11\) the two sheets in order are \((1,4,5,9,3)\) and \((10,7,6,2,8)\); the exact unanchored capacity is five. The first two positive divisors \(1,2\) together with their complements mark residues \(\{1,2,6\}\), an independent set. On the second sheet the anchors are at neighboring indices 2 and 3, and forbid all first-sheet indices except 0. The first-sheet anchor at 0 likewise forbids all second-sheet indices except 2 and 3. Thus anchored capacity is exactly three. A different invariant set of three anchors, \(\{1,3,4\}\), would allow capacity five, so knowing only the number of anchors does not suffice. The actual residue cloud \(\{1,2,3,4,6\}\) has size five. This forces an edge without needing to inspect its endpoints in the capacity test. Restoring them gives the \(-p\) edge \(4\mapsto6\), and the divisor \(18\mid12^2\) gives \(4/37=1/12+1/42+1/1036\).

The remaining proof obligation is arithmetic: force an informative anchored coset, or a different certificate, for at least one \(x\) at each remaining prime. The layer recurrence does not make this quantifier automatic.

## Finite replay

The code scans 82,400 candidate rows with nontrivial residuals at odd primes up to 1,500. It finds 26 rows missed by the unanchored coset-by-coset occupancy bound but certified using the first two, three or four divisors plus their complements. Their anchors alone contain no edge. The scan skips certain low-occupancy tests on large components as marked in the code; 26 is a verified count for this policy, and a lower bound without the skip, not a census of all strategies. The O(|C|) time statement assumes a membership table for the required anchors (the replay uses a direct membership scan because there are at most eight).

```js
function folded(t,inside,k,e=0,required=[]){
  const Q=2*t, mod=(x,n)=>(x%n+n)%n;
  const enc=(i,b)=>mod(i,t)+t*mod(b,2);
  const tau=inside ? u=>mod(k-u,Q) : u=>enc(k-u%t,e-(u>=t));
  const nbr=inside ? u=>[mod(u+t,Q),mod(u+t+1,Q),mod(u-t-1,Q)] :
     u=>[-1,0,1].map(d=>enc(u%t+d,+(u<t)));
  const B=[];
  for(let u=0;u<Q;u++){
    const d=mod(2*(u%t)-k,Q), j=Math.floor(Math.min(d,Q-d)/2);
    (B[j]??=[]).push(u);
  }
  const independent=A=>!A.some(u=>nbr(u).some(v=>A.includes(v)));
  let S=[[]], W=[0];
  for(const U of B){
    if(!U)continue;
    const T=[],V=[];
    for(let h=0;h<(1<<U.length);h++){
      const A=U.filter((x,i)=>h>>i&1);
      if(required.some(u=>U.includes(u)&&!A.includes(u))||A.some(u=>!A.includes(tau(u)))||!independent(A))continue;
      let best=-1;
      for(let i=0;i<S.length;i++)if(independent(A.concat(S[i])))best=Math.max(best,W[i]+A.length);
      if(best>=0){T.push(A);V.push(best);}
    }
    S=T;W=V;
  }
  return W.length?Math.max(...W):-1;
}
const cap=(t,inside,k,e)=>inside?Math.max(0,t-1-(t+k)%2):!e?t:Math.max(0,t-(t%2?3:2+2*(k%2)));
const divs=x=>{const A=[];for(let d=1;d*d<=x;d++)if(x%d===0){A.push(d);if(d*d<x)A.push(x/d)}return A.sort((a,b)=>a-b)};
let rows=0, natural=0, wins=0, clean=0, anchorWins=Array(5).fill(0),ex=[];
for(let p=3;p<=1500;p+=2)if(divs(p).length===2)for(let x=Math.floor(p/4)+1;x<=Math.floor(3*p/4);x++) {
 const a=4*x-p;if(a===1)continue;rows++;
 const ds=divs(x), D=new Set(ds.map(d=>d%a)), L=[];
 for(let z=1;;){L.push(z);z=z*p%a;if(z===1) break;}
 const inside=L.includes(a-1), t=inside?L.length/2:L.length;
 const H=inside?L:L.concat(L.map(z=>a-z)), seen=new Set(), datas=[];
 let old=false;
 for(const c of D)if(!seen.has(c)){
   const C=H.map(z=>z*c%a); C.forEach(z=>seen.add(z));
   const used=C.filter(z=>D.has(z)).length, k0=C.findIndex(z=>z*c%a===x%a);
   const k=inside?k0:k0%t,e=inside?0:Math.floor(k0/t), f=k0<0?(inside?t-1:t):cap(t,inside,k,e);
   if(used>f){old=true;break}
   if(used>=2&&k0>=0)datas.push({C,k,e,f,used});
 }
 if(old||!datas.length)continue; natural++;
 for(let j=1;j<=4&&j<ds.length;j++){
   const R=new Set(ds.slice(0,j).flatMap(d=>[d%a,x/d%a]));
   const direct=[...R].some(z=>R.has(a-z)||R.has((a-p*z%a)%a));
   if(direct)break;
   let win=null;
   for(const {C,k,e,f,used} of datas){
     const required=C.flatMap((z,u)=>R.has(z)?[u]:[]);
     if(!required.length||required.length===used||used+1<f&&t>100)continue;
     const bound=folded(t,inside,k,e,required);
     if(bound<0)throw Error("anchor already independent");
     if(used>bound){win={p,x,a,t,k,e,inside,f,used,bound,anchors:[...R],D:[...D],C};break;}
   }
   if(win){wins++;anchorWins[j]++;if(ex.length<10)ex.push(win);break;}
 }
}
console.log({rows,natural,wins,anchorWins,ex});
```
