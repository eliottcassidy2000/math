# 31 and 217 have the same optimal three-reversal template

Both **31 and 7·31=217** are realized with exactly three backward arcs, and neither has a realization with fewer. They can be made from the **same ordered list of five marked endpoints** by changing only the intervening gap lengths.

Take a<b<c<d<e, and reverse precisely a—c, b—d and b—e from the forward order. There are no other backward arcs. The gap profiles between the five endpoints are

    (0,0,1,1)  →   31 paths,
    (1,2,0,1)  →  217 paths.

All edges involving an unmarked vertex point forward. Thus these are exact outputs of one template, not merely the same congruence or the same construction type. The 31 profile is a seven-vertex witness; six-vertex witnesses from [the two-defect follow-up](https://github.com/eliottcassidy2000/math/blob/fcea4acce77dd85eec91f65e8ac1786cd0bd472d/research/hardy-chan-pak-two-defect-shared-endpoint-exact-spectrum.md) are not needed to share the template.

## An exact one-gap rigidity

Hold the first three gap lengths fixed in each profile and vary the final gap independently, writing r for the smaller-count family and s for its prospective partner. When the lengths are positive the exact counts are

    A(r) = 9 + 11·2^r,        B(s) = 59 + 79·2^s.

At length zero the values are A(0)=19 and B(0)=129. The formulas do not rely on fitting a finite sequence. In a Hamiltonian path, if e→b is not used then e must be last (it has no other outgoing arc). Every vertex in the last gap is in that final increasing run, and its nonemptiness is the only dependence on its length: it can break the forbidden forward adjacency b→e. If e→b is used, d→b cannot also occur, since both lead to b. There are at most two backward arcs in the path, the other being c→a. Regardless of their order, every last-gap vertex has exactly two allowable increasing runs: the one ending at e and the final run. A possible run ending at c lies too far left. Their placements cannot alter a forbidden forward adjacency among earlier endpoints, and b,e are already in different runs. Thus each valid pattern on all other vertices gives either a length-independent count or exactly 2^length. The first two positive lengths determine the coefficients, and the zero lengths are checked separately by the exact subset recurrence below.

The equation B(s)=7A(r) reduces, for positive lengths, to

    79·2^s − 77·2^r = 4.

If r=s, this forces r=s=1. If they differ, the smaller must be 2 by taking the exponent of two; in either case the other odd coefficient would have to divide 312, which it does not. The zero-length cases also cannot match. Therefore the 31→217 pair is **unique** even if those final gaps can be stretched independently with no cutoff.

## All-order sparse certificate

By the [sparse-reversal compression theorem](https://github.com/eliottcassidy2000/math/blob/6f532e62ca4abca884e42a820a9ec90183d4cce0/research/gauss-chan-pak-sparse-reversal-compression-and-typical-lower-bound.md), after removing singleton strong components a realization with k reversals has at most 2k+floor(log₂ H) vertices. Hamiltonian counts multiply over strong components. Every nonsingleton strong component has more than one path (it has a directed triangle); therefore target 31 has one nonsingleton component, and 217 could have either one or a split into 7 and 31. The search excludes 7 at cost at most three, so the split is impossible. Ordering the components consecutively never increases the reversal count.

The complete strong-core census is:

| Target | Minimum reversals | Orders at that cost | Labelled reversal lists in the chosen linear order | Isomorphism types |
|---|---:|---|---|---|
| 7 | not attained with ≤3 | — | — | — |
| 31 | 3 | 6, 7 | 10, 14 | 2, 2 |
| 217 | 3 | 9 | 4 | 4 |

The 31 six-vertex types are converse partners; both seven-vertex types are self-converse. The 217 cores form two converse pairs. Thus the two counts have the same minimum cost across *all* vertex budgets, and the 217 side genuinely needs at least nine vertices at that cost. This is a sparse two-target result, not arbitrary Chan–Pak coverage.

The replay enumerates the reversal lists, rejects nonstrong cores, and counts directed paths by endpoint and used subset. Whenever a partial subset already has more than H paths, the whole board does as well: any directed path extends by repeatedly inserting a new vertex (prepend, append, or insert at an orientation change), and deleting those new vertices recovers the original path. Thus that early exit is safe. The subset counts before exit fit in 16 bits in this bounded replay.

```js
function hpCapped(n,E,target){
 const N=1<<n,M=N-1,A=Array.from({length:n},(_,i)=>M^((1<<(i+1))-1));
 for(const [i,j] of E){A[i]^=1<<j;A[j]^=1<<i}
 function close(S){let old=0;while(S!==old){old=S;let p=old;while(p){const q=p&-p,i=31-Math.clz32(q);p^=q;S|=A[i]}}return S}
 if(close(1)!==M)return 0;
 for(let p=M^1;p;){const q=p&-p;p^=q;if(!(close(q)&1))return 0;}
 const D=new Uint16Array(N*n);
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let S=1;S<N;S++){
  let p=S,z=0;
  while(p){const q=p&-p,i=31-Math.clz32(q);p^=q;const d=D[S*n+i];if(!d)continue;
   z+=d;if(z>target)return target+1;
   let t=A[i]&~S;while(t){const b=t&-t,j=31-Math.clz32(b);t^=b;D[(S|b)*n+j]+=d;}
  }
  if(S===M)return z;
 }
 throw Error("no state");
}
function scan(n,k,target){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j,((1<<j)-1)^((1<<i)-1)]);
 const P=[],ALL=(1<<(n-1))-1,out=[];
 function go(start,cover){if(P.length===k){
  if(cover===ALL&&hpCapped(n,P,target)===target)out.push(P.map(p=>p.slice(0,2)));return;}
  for(let j=start;j<=E.length-(k-P.length);j++){P.push(E[j]);go(j+1,cover|E[j][2]);P.pop();}
 }
 go(0,0);return out;
}
function canonical(n,E,rev=false){
 const R=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i<j)));
 for(const [i,j] of E)R[i][j]=0,R[j][i]=1;
 let best=Infinity;
 function go(L,M){if(L.length===n){let a=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)a=2*a+(rev?R[L[j]][L[i]]:R[L[i]][L[j]]);if(a<best)best=a;return}
  for(let i=0;i<n;i++)if(!(M>>i&1)){L.push(i);go(L,M|1<<i);L.pop();}
 }go([],0);return best;
}
for(const H of [7,31,217]) {
 const hist={},classes={};
 for(let k=1;k<=3;k++)for(let n=3;n<=2*k+Math.floor(Math.log2(H));n++){
  const a=scan(n,k,H);if(a.length){
   hist[k+":"+n]=a.length;classes[k+":"+n]=[...new Set(a.map(E=>canonical(n,E)))].sort((a,b)=>a-b);
  }
 }
 const expected={7:[{},{}],31:[{"3:6":10,"3:7":14},{"3:6":[1154,1161],"3:7":[32834,32923]}],
 217:[{"3:9":4},{"3:9":[268470275,268503130,268506187,272630174]}]}[H];
 if(JSON.stringify([hist,classes])!==JSON.stringify(expected))throw Error(JSON.stringify({H,hist,classes}));
}
function A(g){const p=[0];for(const x of g)p.push(p.at(-1)+1+x);
 return hpCapped(p.at(-1)+1,[[p[0],p[2]],[p[1],p[3]],[p[1],p[4]]],30000);}
for(let r=0;r<=5;r++){
 const a=A([0,0,1,r]),b=A([1,2,0,r]);
 if(a!==(r?9+11*2**r:19)||b!==(r?59+79*2**r:129))throw Error("stretch "+r);
}
```
