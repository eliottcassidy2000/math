# Which one-star spectral banks work over larger even fields?

[The binary fixed-star theorem](https://github.com/eliottcassidy2000/math/commit/6ebc5c19c2e3e29b49a6a9ada2de6a5ad01384b8) gives n probes, and [Shannon's binary refinement](https://github.com/eliottcassidy2000/math/commit/fa73d56e497c8c5cf8fb2a439c86b34882e0fde3) gives all bad hyperplanes and the cost of one missing report. Neither the minimum size nor the obstruction geometry changes over F_q for q even. But **the even-order single-erasure penalty drops from two extra reports to one as soon as q≥4**. This is a literal palette-size effect in the same spectral matrix identity.

## Classification

Use the notation B,c,M,N,D of the binary theorem, now over F_q of characteristic two. Here N is the vector M(XI−B)⁻¹c, not the number of vertices. [Cauchy's one-star law](https://github.com/eliottcassidy2000/math/commit/f6c589fe799252b47e37d9599d5c1bc14cc56894) gives output D(M+xᵀN), with no common prime between M and all entries of N. Also cᵀ(XI−B)⁻¹c=(n mod 2)/X as before: cᵀB^(2j)c=(cᵀB^jc)², and all positive odd powers have zero quadratic values. Star columns are allowed to use the whole palette F_q.

For n≥2 a bank works universally by ordinary gcd exactly in the following cases.

* **Even n:** its image in V/⟨c⟩ affinely spans that quotient. The bad hyperplanes in V are precisely xᵀw=h, with w≠0 and cᵀw=0, and h arbitrary.
* **Odd n:** the bank linearly spans V, and its affine hull is either all of V or a hyperplane xᵀw=h with h≠0 and cᵀw=0. Equivalently the bad hyperplanes are xᵀw=0 with any nonzero w, and xᵀw=h≠0 when cᵀw≠0.

To prove sufficiency in even order, the differences of a full affine span already span the quotient. If an irreducible f divides all residuals, reduce modulo f. The differences force all the pairings with N to vanish, since cᵀN=0. Then M vanishes too, contradicting the reduced common denominator. The identical argument works in odd order when the affine hull is full. For the remaining odd-order good hyperplane, the bank spans linearly, so f dividing M is impossible. At a root α of f not dividing M, the evaluations xᵀ(N/M)(α)=1 on a spanning bank imply (N/M)(α)=w/h. But X divides M and α≠0. The resolvent identity gives cᵀ(N/M)(α)=1/α, a contradiction. Thus extension-field roots beyond F_q cannot impose further bank restrictions.

## Every bad hyperplane has a literal obstruction

For h=0 and even-weight normal in the generalized sense cᵀw=0, first suppose w is not proportional to c. Choose t solving cᵀt=1, wᵀt=0 and take B=wtᵀ+twᵀ. Then Bc=w, Bw=0, since wᵀw=(cᵀw)²=0. Thus M=X² and N=Xc+w, giving the extra factor X. If w is proportional to c, take B=0. For h=0 and s=cᵀw≠0 (needed only in odd order), split V dot-orthogonally as ⟨w⟩ and w⊥, take B zero on the first and invertible alternating on the second. This is possible since wᵀw=s²≠0 and the second has even dimension. The residue of (XI−B)⁻¹c at zero is w/s, so N(0) is a nonzero multiple of w, giving the same obstruction.

For h≠0 rescale w so h=1. In even order prescribe an invertible alternating B with Bw=c. For this, put the nondegenerate alternating form on ⟨w,v⟩ with w,v pairing to 1, where cᵀv=1, and extend by a nondegenerate alternating form on a complementary subspace of ker(cᵀ) to ⟨w⟩. The resulting form pairs w against cᵀ; B is its matrix in the original coordinates. Then M(0)≠0 and (N/M)(0)=w, realizing X as a common additional factor.

In odd order with s=cᵀw≠0 set α=1/s and v=αw+c. Both cᵀv and wᵀv vanish. The alternating matrix

    B = (vwᵀ+wvᵀ)/s²

has Bw=v and Bv=0. It has square zero because its image is in ⟨v,w⟩ and its action there has square zero. Since α≠0, (αI−B)w=c and M(α)≠0. Thus the whole hyperplane has an extra linear divisor at α. The zero-v case is included. This establishes necessity and shows that the exact worst number of reports to erase to cause failure is the minimum number of probes outside a bad hyperplane.

## Budget, one erasure, and counts

With no erasure both parities need exactly n stars: use an affine basis of the even quotient or of one good odd hyperplane. For one erasure, n+1 is necessary by deletion. In odd order put n+1 points in one good hyperplane so that any n form an affine basis. Do the same in the even quotient for q≥4. Both reduce to an affine space of dimension n−1. Choose the first n points as an affine basis and prescribe a dependence on all n+1 with nonzero coefficients summing to zero. Define the last point using that equation. The unique dependence has full support, proving that every deletion leaves an affine basis. When n+1 is even all coefficients can be 1. When n+1 is odd and q≥4, use 1,a,1+a with a≠0,1 and fill the remaining even number with ones. In characteristic two with only two colors, the odd-length dependence cannot sum to zero. Thus this calculation identifies precisely where the binary even-order obstruction enters; the exact binary n+2 construction is in Shannon's note.

The exact fractions of i.i.d. ordered n-probe banks that work simultaneously on *all* old cores are also immediate:

    n even:  Π_(i=1)^(n−1) (1−q^(−i)).
    n odd:   q⁻¹ (1−q^(−(n−1))) Π_(i=1)^(n−1) (1−q^(−i)).

For the even case count affine bases in the quotient and allow q lifts per point. For the odd case the n probes must lie in exactly one allowed affine hyperplane. There are q^(n−1)−1 such hyperplanes, written with right side one, and each has q^(n−1)|GL(n−1,q)| ordered affine bases. These fractions concern banks uniform against *every* core, not Cauchy and Gauss's success probability against a single core.

## Literal replay

The replay computes every extension using matching weights (n=2 or 3) and compares the gcd condition with the classification on all bank sizes through three. It checks 44,546 banks over F₂ and F₄. For n=2 and F₄ the exact single-erasure example is any three quotient values that are all different, which is impossible over F₂.

```js
function check(q,n){
 const add=(a,b)=>a^b, mul=(a,b)=>{
   let z=0;for(;b;b>>=1,a<<=1){if(a&q)a^=q===2?3:7;if(b&1)z^=a;}return z;
 };
 const inv=a=>{for(let i=1;i<q;i++)if(mul(a,i)===1)return i;throw Error('zero');};
 const trim=p=>{while(p.length&&!p.at(-1))p.pop();return p;};
 function gcd(a,b){
   a=a.slice();b=b.slice();
   while(b.length){
     const c=inv(b.at(-1));
     while(a.length>=b.length){
       const h=a.length-b.length,t=mul(a.at(-1),c);
       for(let j=0;j<b.length;j++)a[h+j]^=mul(t,b[j]);
       trim(a);
     }
     [a,b]=[b,a];
   }
   return a.length?a.map(x=>mul(x,inv(a.at(-1)))):a;
 }
 const V=Array.from({length:q**n},(_,x)=>Array.from({length:n},(_,i)=>Math.floor(x/q**i)%q));
 const rows=(n===2?V.map(x=>[x[0]]).slice(0,q):V).map(([a,b,c])=>{
   const p=V.map(([x,y,z])=>n===2?[a^x^y,1]:[mul(a,z)^mul(b,y)^mul(c,x),a^b^c^x^y^z,1]);
   return [p,p.reduce(gcd,[]).join(',')];
 });
 const dot=(u,v)=>u.reduce((s,b,i)=>s^mul(b,v[i]),0);
 const H=[];
 for(const w of V.slice(1)){
   if(w.find(x=>x)!==1)continue;
   const s=w.reduce(add,0);
   for(let h=0;h<q;h++)if(n%2?(h===0||s!==0):s===0)
     H.push(V.map(v=>dot(w,v)===h));
 }
 let probes=0,good=0;
 function run(list,j,size){
   if(list.length===size){
     const expected=!H.some(h=>list.every(x=>h[x]));
     const actual=rows.every(([p,D])=>list.reduce((z,x)=>gcd(z,p[x]),[]).join(',')===D);
     if(actual!==expected)throw Error([q,n,list]);
     probes++;good+=actual;return;
   }
   for(let k=j;k+size-list.length<=V.length;k++)run(list.concat(k),k+1,size);
 }
 for(let t=1;t<=(n===2?3:n);t++)run([],0,t);
 return {q,n,probes,good};
}
for(const q of [2,4])for(const n of [2,3])console.log(check(q,n));
```
