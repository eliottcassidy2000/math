# The exact once-only feedback criterion for arbitrary binary omissions

Extend [Lagrange’s subspace and span laws](https://github.com/eliottcassidy2000/math/blob/2d8dbdaba213532f35c3de898a12c03b8f82028b/research/one-lie-omitted-syndrome-span-and-subspace.md) and [Ramanujan’s punctured-plane-free case](https://github.com/eliottcassidy2000/math/blob/d6a7a678a83f0b2e2c10c4b98abd6c860eb488b3/research/ramanujan-omitted-sum-free-syndromes-feedback-span-threshold.md). The input is zero or an allowed nonzero vector of V=F₂^n. The omitted set E consists of known forbidden nonzero vectors, and E₀=E∪{0}. Ask nonzero linear forms adaptively, each at most once, with one adversarial wrong reply; only decide zero versus nonzero. Set d=max{dim K: K⊆E₀}, r=n−d, with d≥1 and r≥2.

**The exact adaptive budget is r+2 if and only if** there exists a (d−1)-dimensional subspace L⊆E₀ for which the **whole omitted cosets** span V/L:

    span{v+L : v+L ⊆ E₀} = V/L.

Otherwise it is r+3. Ordinary span of E is not enough when d>1. For d=1, L is zero and the condition reduces to ordinary omitted span. If E₀ is only a subspace K, the condition fails, as expected. This is a query geometry theorem, not a claim that all omissions are faces of a surface or that all queries exist as physical arithmetic reports.

### Why the lower bound sees full cosets

An all-zero prefix with one remaining read must already exclude every rival. If a rival is still consistent, it can give a legal final answer and zero can mimic that answer with its one lie. Thus the first r+1 queries on a hypothetical r+2 reader have a linear map A with no allowed rival mapping to weight 0 or 1. Such a prefix exists: with only r queries rank is at most r, and if the kernel is omitted then rank is at least r. At rank exactly r the map is onto; a full unit fiber plus the kernel would give an omitted subspace of dimension d+1. Therefore no decision of zero can occur before r+1.

**Rank r+1.** The kernel L has dimension d−1 and is contained in E₀. Each unit fiber is completely omitted. These r+1 fibers give a basis of V/L.

**Rank r.** The kernel K has dimension d and is contained in E₀. The image contains no unit word: a whole unit fiber, together with K, would enlarge the omitted subspace. Its image is therefore precisely the even-weight hyperplane of F₂^(r+1): a codimension-one hyperplane avoiding every unit word has all-one normal.

Change the (r+1)st response to one after the same first r zero responses. Zero and all allowed rivals in the fibers of e_i+e_(r+1) have spent the lie. Each such fiber has an allowed vector, since a whole omitted K-coset would enlarge K. The one remaining permitted form g must be one on every such allowed vector. If g annihilates K, it descends to the even hyperplane and agrees on its basis e_i+e_(r+1) with the last form already read. That repeat is prohibited. If g does not annihilate K, then L=K∩ker g has dimension d−1. The g=0 halves of those r fibers are whole omitted L-cosets, and the nonzero K/L coset is also omitted. Their r+1 images are a basis of V/L. This gives the same certificate as in the full-rank case via a different physical branch.

### Sufficiency and a sharp example

Given those whole omitted cosets, open by r+1 quotient coordinate forms using their basis. No allowed true word is zero or one-hot. Two observed ones decide nonzero, and all zero decides zero. If exactly one observed bit is positive, every surviving rival has precisely two true ones, one at that position, and has spent its lie. Zero likewise has spent its lie. The sum of the r *other* forms separates them and is fresh since r≥2. Total r+2. Without the certificate, use Lagrange’s r+3 strategy: in the quotient by a maximal omitted K read a basis and its sum; on the one-hot branch read fresh g and g+f with g nonzero on K and f the positive query. Their XOR gives the repair.

In dimension four take these two seven-element omitted sets (integers encode binary masks):

- E={1,2,3,4,5,8,9} passes. Mod the line {0,1}, the wholly omitted cosets {2,3},{4,5},{8,9} span.
- E={1,2,3,4,5,6,8} fails. For any line spanned by an omitted vector below 8, the fiber through 8 has no second omitted point, so no whole coset projects to the fourth coordinate. For the line through 8, there is no whole nonzero omitted coset at all.

Both have d=2 and span all of V, but need respectively four and five reads. The fast criterion requires at least (r+2)·2^(d−1)−1 omissions, and this is sharp at every d≥1 and r≥2: take precisely the lift of zero and the unit vectors under a quotient by L of dimension r+1. In the quotient the largest omitted subspace has dimension one, so in V the largest has dimension d as required.

### Empty omission set control

When d=0 and n≥3 the once-only budget is n+3. The same last-one argument rules out n+2: K=0 and the only separating form is a repeat. For n≥4 open in the even circuit (basis and sum); on any one-hot branch split the sum of the other n forms into two groups of size at least two. Both sums are fresh and their XOR is the old positive form. For n=3 the three fresh forms are the pair sums of the even-circuit forms. On the three rivals in the late branch each fresh form is one on two of the three, with distinct zero positions, so any two fresh forms detect all rivals. This control is not needed for the theorem about nonempty omissions.

### Finite controls

The following uses the explicit decision-tree evaluator from [the subspace analysis](https://github.com/eliottcassidy2000/math/blob/2d8dbdaba213532f35c3de898a12c03b8f82028b/research/one-lie-omitted-syndrome-span-and-subspace.md), independent of the quotient proof:

```js
function budget(n,E,copies){
 const N=1<<n, full=(1<<N)-1;
 const root=full^E;
 const parity=x=>{let r=0;while(x){r^=x&1;x>>=1;}return r;};
 const Q=Array.from({length:N},(_,q)=>Array.from({length:N},(_,x)=>x)
   .reduce((m,x)=>m|(parity(q&x)<<x),0));
 const mem=new Map();
 function go(A,B,U,W,d){
  const Z=A|B;
  if(!(Z&1)||Z===1)return true;
  if(!d || (d===1 && ((A&1)||(A&~1))))return false;
  const key=[A,B,U,W,d].join();
  if(mem.has(key))return mem.get(key);
  for(let q=1;q<N;q++)if(!(W>>q&1)){
   const S=Q[q], R=full^S, V=U|(1<<q), T=copies===1?V:W|(U&(1<<q));
   if(go(A&R,(B&R)|(A&S),V,T,d-1)&&go(A&S,(B&S)|(A&R),V,T,d-1)){
     mem.set(key,true);return true;
   }
  }
  mem.set(key,false);return false;
 }
 for(let k=1;k<=8;k++)if(go(root,0,0,0,k))return k;
}
const mask=xs=>xs.reduce((m,x)=>m|(1<<x),0);

const out=[budget(4,mask([1,2,3,4,5,8,9]),1),
           budget(4,mask([1,2,3,4,5,6,8]),1),
           budget(3,0,1)];
if(out.join()!=="4,5,6")throw Error(out);
```
