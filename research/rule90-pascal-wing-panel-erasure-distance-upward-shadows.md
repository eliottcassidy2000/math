# Missing rows of a Pascal wing panel: exact ambiguity weights

The [Rule 90 wing incidence panel](https://github.com/eliottcassidy2000/math/blob/05a3f4ce74358558a1f06d19161e09db1a04e1b5/research/euler-rule30-wing-pascal-panel-exact-overlap.md) has an exact inverse-erasure theorem. Take a **single shared binary source tape** indexed by subsets of an m-element set, and record the parity of its taps at each Pascal row D, summing over source indices r subset D. Remove a chosen family E of read rows. If E is nonempty, the smallest nonzero invisible source change has weight

    2^(m - max_{A in E} |A|).

More generally the fewest source addresses that can support r independent invisible changes is exactly

    min_{A_1,...,A_r distinct in E} | up(A_1) union ... union up(A_r) |,

where up(A) is the family of all supersets of A. This can be much smaller than multiplying the single-change distance by r. The models of independent ray source bits and one common tape are different; this result is about the latter.

## Proof

Let T be the matrix of the subset-sum reads over F_2. Then T squared is the identity: an interval of the subset lattice has even size except when its endpoints coincide. Thus an invisible source tape is T applied to any coefficient vector supported in E. Identify tapes with functions on the Boolean cube. A unit coefficient at A maps to the evaluation of the squarefree monomial x_A at the cube vertices, whose support is up(A).

The monomial subspace on any r chosen labels achieves the displayed union size. For the opposite inequality, let V be any r-dimensional subspace of invisible functions, and let U be its union of supports. In the squarefree polynomial representation choose a basis in row echelon form with r distinct leading monomials A_1,...,A_r in E, using degree-lex order. For each B in the union of their upper shadows, take the corresponding basis polynomial and multiply by x_(B minus A_i), reducing squares by x_i²=x_i. The product still vanishes outside U. Its leading monomial is B: the leading product is already squarefree, every other product is smaller by multiplicativity of the order, and reducing squares only decreases degree. Choose one such function for each distinct B. These functions are independent by their distinct leaders, but the space of functions supported in U has dimension |U|. This proves the lower bound without any independent-read approximation.

## Consequences and scope

- If no rows are erased, all tapes are determined. Otherwise put D equal to the stated minimum nonzero weight. Against erased *rows*, source vectors with at most s nonzero entries are all distinguishable exactly when 2s<D. The converse partitions a minimum-weight invisible change into two disjoint supports of size at most s. This is a sharp result about source sparsity, not errors in the retained read values.
- On a 64-address panel (m=6), if all two-element rows are erased, one ambiguity needs 16 positions. Two independent ambiguities can fit on 24 positions by using two erased pairs with one shared element; disjoint pairs would need 28. The footprint argument shows that mixing arbitrary coefficients cannot beat 24. This uses the actual labels, not only the erasure count.
- The same inverse applies to a named common Pascal parity tape in an abstract Gilbreath model. It does not tie together actual Rule 30 source values on distinct rays, and does not give an integer absolute-difference or prime-bound proof.

## Exact replay

For m<=3 the following enumerates all reduced-echelon subspaces (including 417,199 at m=3), then checks every erasure family and allowed dimension. There are 1,336 comparisons.
```js
const pc=x=>{let q=0;while(x){q++;x&=x-1;}return q;};
function run(m){
 const n=1<<m,L=1<<n;
 const T=Array.from({length:L},(_,x)=>{
   let y=0;for(let D=0;D<n;D++)for(let r=D;;r=(r-1)&D){y^=((x>>r)&1)<<D;if(!r)break;}
   return y;
 });
 const best=Array.from({length:L},()=>Array(n+1).fill(n+1));
 let subspaces=0;
 for(let P=0;P<L;P++){
   const pivots=Array.from({length:n},(_,i)=>i).filter(i=>(P>>i)&1), q=pivots.length;
   function fill(k,E,S){
     if(k===q){best[E][q]=Math.min(best[E][q],pc(S));subspaces++;return;}
     const i=pivots[k],M=(L-1)^((1<<(i+1))-1),A=M&~P;
     for(let r=A;;r=(r-1)&A){const x=(1<<i)|r;fill(k+1,E|x,S|T[x]);if(!r)break;}
   }
   fill(0,0,0);
 }
 let checks=0;
 for(let E=0;E<L;E++){
   let rhs=Array(n+1).fill(n+1),lhs=Array(n+1).fill(n+1);
   for(let X=E;;X=(X-1)&E){
     let U=0;for(let i=0;i<n;i++)if((X>>i)&1)U|=T[1<<i];
     rhs[pc(X)]=Math.min(rhs[pc(X)],pc(U));
     for(let r=0;r<=pc(E);r++)lhs[r]=Math.min(lhs[r],best[X][r]);
     if(!X)break;
   }
   for(let r=0;r<=pc(E);r++){if(lhs[r]!==rhs[r])throw [E,r,lhs[r],rhs[r]];checks++;}
 }
 return {m,subspaces,checks};
}
console.log([1,2,3].map(run));
```
