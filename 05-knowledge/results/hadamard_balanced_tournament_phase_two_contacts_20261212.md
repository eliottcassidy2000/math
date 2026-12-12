# The weighted degree ledger and a two-contact phase reader

Fix a labeled cyclic-triple bank. Its Gallai hierarchy is fixed; each prime (indecomposable) quotient has a converse phase, and each linear quotient a permutation of its children. The triangle-class premise is the cyclic-triple theorem of [Boussaïri–Ille–Lopez–Thomassé](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf); see also the previous four-cycle reader. The choices are independent because a triple crossing blocks can be cyclic only if it meets three distinct blocks.

## Exact loss under degree compression

At a node of the hierarchy, let child sizes be w_i, W=sum w_i, and use a skew sign matrix S, positive in position ij if i points to j. The contribution of this node to d^+(v)−(n−1)/2 at any vertex in child i is f(v)=(S w)_i/2, extended by zero outside the node. Indeed, the score contribution is the total weight of the beaten children, and W−w_i is the weight available. Summing along the ancestral chain accounts for each other vertex exactly once. Every f has total zero. Contributions at different nodes are orthogonal under counting measure, because they have disjoint supports or the ancestor is constant where the descendant sums to zero.

The indexed degree vector therefore determines the contribution at each node: subtract the mean of centered scores on the node from its mean on each child. At a linear node sort the child scores, after adding back (W−w_i)/2 to read the number of outgoing vertices outside the child. These numbers strictly decrease along the order. At a prime node the phase is invisible exactly when S w=0. Consequently inside a fixed labeled triangle bank, every nonempty indexed degree fibre has exactly 2^b boards, where b is the number of balanced prime nodes. More quantitatively, changing just the prime phases on a set K of nodes changes the squared degree distance by the sum over K of sum_i w_i (S w)_i². There is no cancellation across scales.

At even arity, S is nonsingular: mod 2 it is I+J, invertible in even dimension. At odd arity r, rank is r−1 since every principal minor of size r−1 is nonsingular. The kernel generator is the alternating vector of principal Pfaffians with one row and column deleted (apply Pfaffian expansion after duplicating a row and column). Each such Pfaffian is odd because the corresponding matrix mod 2 has an odd number of perfect matchings. Thus the only possible invisible weights at a given prime node form a single integral ray if the generator can be chosen all positive, and no positive ray otherwise. The primitive ray has all odd coordinates.

## The path count is a quotient invariant; the continuation need not be

An inversion of any module has a literal bijection on directed Hamiltonian paths: reverse each maximal contiguous run inside the module, leave the outside in place, and use the fact that every outside vertex has uniform contact with the module. The same works for any ordered family of vertex-disjoint paths, including empty slots, and on any prescribed induced subset. It also works on cycle packings by reversing maximal cyclic runs (reverse a whole cycle if it is contained in the module). The cyclic-triple theorem says that interval inversions generate a triangle fibre, so every triangle fibre has the same unrooted Hamilton and path-cover counts and unrooted marked-by-length cycle packing counts. Even all induced-subset versions of these statistics do not separate the fibre.

Now let vertices 0,1,2 form a directed triangle; they all point to 3, which points to 4, which points back to 0,1,2. Reverse only the inner triangle for the other state. Both boards have H=15, the same degree vector and the same triangle bank. No single identical apex can tell them apart even up to isomorphism: it assigns two contact types to three vertices, and swapping any pair of equal type reverses the cycle while preserving all its other contacts. With two apexes the three inner vertices can receive distinct contact types. Explicitly use bit mask 1 for vertex 5 and mask 35 for vertex 6 (bit i=1 iff the later vertex points to i); the two physical totals are 75 and 73. The formerly invisible balanced phase is now a +2 switch. This is a seven-vertex, two-new-contact result, not a continuation theorem.

All 2,048 two-apex choices can be compared by the following exact JS replay. The absolute gaps have multiplicities 0:1304, 2:120, 4:168, 6:144, 8:168, 10:96, 12:24, 14:24. The same test using mask pairs (1,2) gives 81 and 87.

```js
function H(E){const n=E.length,d=new Int32Array(n*(1<<n));
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let s=1;s<(1<<n);s++)for(let i=0;i<n;i++)if(d[s*n+i])for(let j=0;j<n;j++)
  if(!(s>>j&1)&&E[i]>>j&1)d[(s|1<<j)*n+j]+=d[s*n+i];
 return d.slice(((1<<n)-1)*n).reduce((a,b)=>a+b,0);
}
function board(r,m,k){const E=Array(k===undefined?(m===undefined?5:6):7).fill(0);
 const arc=(i,j)=>E[i]|=1<<j;
 for(let i=0;i<3;i++){const j=(i+1)%3;if(r)arc(j,i);else arc(i,j);arc(i,3);arc(4,i);}
 arc(3,4);[m,k].forEach((b,t)=>{if(b===undefined)return;const j=t+5;
 for(let i=0;i<j;i++)(b>>i&1)?arc(j,i):arc(i,j)});
 return E;
}
const hist=Array(15).fill(0);
for(let m=0;m<32;m++){
 if(H(board(0,m))!==H(board(1,m)))throw Error('one-apex');
 for(let k=0;k<64;k++)hist[Math.abs(H(board(0,m,k))-H(board(1,m,k)))]++;
}
console.log(hist,H(board(0,1,35)),H(board(1,1,35)));
```
