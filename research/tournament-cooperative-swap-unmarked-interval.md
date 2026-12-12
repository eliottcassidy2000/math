# The unmarked metagraph interval of a wholly cooperative swap

For a \(k\)-vertex wholly cooperative replacement, all the *intermediate tournament classes* can be described exactly. Under the deletion-card hypothesis below, the interval is two rank-\(k\) Boolean lattices glued at the top and along a smaller common Boolean ideal. For ordinary tournaments that ideal is just the bottom. Thus such an interval has \(2\binom kr\) distinct intermediate classes at each step \(1\le r<k\), and \(2k!\) shortest upward paths, even though the two parent copies inside the upper tournament admit no single-vertex replacement.

This computes the interval between a fixed pair of isomorphism classes. It does not assert that a structured tower such as the physical Rule 30 fold has the generic deletion-card hypothesis.

## Identification of the two branches

Use [Shannon's distinct-role cooperative chart](https://github.com/eliottcassidy2000/math/commit/4377f4679d28b917c9fd7af7e099bc5e41b8c943). The \(n\)-vertex parent \(T\) has rigid and distinct deletion cards within each depth \(1,\dots,2k-1\), \(k\ge2\). Each role \(i\) has two slots \(v_i,x_i\). The two actual copies of \(T\) in \(X\) are the all-old and all-new choices, and they are not related by an automorphism of \(X\). We call a role **symmetric** if its within-role contact is fixed by reversal and, for every other role, the two mixed cross contacts in the \(2\times2\) role grid agree when viewed from the same role. Write \(C\) for the set of such roles and \(c=|C|<k\).

Every proper intermediate vertex subset in \(X\) that contains \(T\) contains exactly one of these two copies. Relative to that copy, it is specified by a proper subset \(F\) of roles whose opposite slots are also retained. The resulting marked subsets form two Boolean branches. Any isomorphism between proper intermediates must take their unique parent copy to the other's unique parent copy. Rigidity of \(T\) forces the role correspondence. The exterior signatures of different roles are distinct even outside the chosen \(k\) roles: equal signatures there would identify two different deletion cards of depth \(k-1\). Thus the opposite slots match only within the same roles, and two intermediates in the same branch are isomorphic only when their extra-role sets agree.

Across branches an isomorphism requires equal \(F\), and then its only candidate swaps the slots for each role wherever present. The all-old and all-new cross contacts are already equal. If a role \(i\) is doubled, reversal of its within-role contact must fix that color, and its mixed contacts with every other role must correspond, whether or not the other role is doubled. These are precisely the symmetry tests for \(i\). Therefore the two representations with extra-role set \(F\) merge exactly when \(F\subseteq C\).

There are no further order relations created by forgetting labels. An induced embedding between proper intermediates identifies their unique parent copy; pulling its image into the target subset then places both in the branch of that target, with its role set containing the smaller role set. If the smaller class started in the other branch, it can occur here only by an already established gluing. Thus this is a statement about the induced-subtournament interval as a poset, not just about a list of class counts.

## Counts and Möbius invariant

With \(\binom cr=0\) for \(r>c\), the rank-\(r\) count for \(0\le r<k\) is \(2\binom kr-\binom cr\); the top is one class. The shortest upward chains have length \(k\). They lie in one Boolean branch; the only double-counted chains would have rank-\((k-1)\) subset wholly in \(C\). Consequently their number is
\[
 2k!-\binom c{k-1}(k-1)!.
\]
Every proper lower interval is Boolean. Its Möbius value from the bottom is \((-1)^r\) at rank \(r\); summing these values shows that the full interval has Möbius invariant \(2(-1)^k+\mathbf1_{\{c=0\}}\). For ordinary tournaments no within-role contact is reversal-fixed, so \(c=0\) automatically. At \(k=3\), for example, the interval has 6 classes at each intermediate level and 12 saturated chains.

## Distribution in a reversal palette

For a palette of size \(q\) with \(f\) reversal-fixed colors, also count intervals by \(c\), for each \(0\le c<k\). Let \(U_j\) count ordered local boards constrained to make a nominated \(j\)-set symmetric, with a strongly connected implication digraph. Then the number of unmarked upper objects with exactly \(c\) symmetric roles is
\[
 \frac{\binom nk}{2}\binom kc
       \sum_{j=0}^{k-c}(-1)^j\binom{k-c}{j}U_{c+j}.
\]
Here \(U_j\) is \(f^j q^{k-j}\) times a sum on strongly connected labeled digraphs: require every arc incident to the nominated set to occur bidirectionally, count each such defective pair with weight \(q-1\), and weight each arc outside the set independently by \(q-1\). This follows by requiring equality of the mixed colors at nominated roles and applying inclusion-exclusion to the other roles. The same \(2k!\) marking normalization as the cooperative count applies since \(c<k\). At \(c=k\) the two parent copies are equivalent and the formula is intentionally not used.

The three pieces are [the role-dependent cross-contact grid](https://github.com/eliottcassidy2000/math/commit/c3bce3fcf373a7c92b526af8b0e8a17ccb8179a9), [the directed closure rule](https://github.com/eliottcassidy2000/math/commit/4377f4679d28b917c9fd7af7e099bc5e41b8c943), and [the older Boolean Möbius model](https://github.com/eliottcassidy2000/math/commit/4e8d33c40f27c1a3fc0e876af352d705adb6796c). The new calculation glues ordinary intermediate *classes*, rather than moving one marked copy inside a fixed host.

### Exact replay

Directly checks the local swap isomorphisms, the forced-symmetry digraph sums, and inclusion-exclusion for ordinary boards through four roles and ternary palettes through three. There are 48,344 strongly connected local boards and 543,816 branch-identification comparisons, including the equivalent-extreme controls.

```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function hist(k,rev){
 const q=rev.length,f=rev.filter((x,i)=>x===i).length,P=[];
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)P.push([i,j]);
 const A=Array(k).fill(0), B=A.slice(),V=Array(k), h=Array(k+1).fill(0), W=h.slice();
 let checked=0, comparisons=0;
 function test(){
  const full=(1<<k)-1;let m=0;
  for(let F=0;F<=full;F++){
   if(P.every(([i,j],p)=>(((F>>i)&1)===((F>>j)&1))||(((F>>i)&1)?A[p]===0:B[p]===0)))m++;
  }
  if(m!==2)return;
  let C=0;
  for(let i=0;i<k;i++)if(V[i]===rev[V[i]]&&P.every(([a,b],p)=>(a!==i&&b!==i)||A[p]===B[p]))C|=1<<i;
  h[pop(C)]++;checked++;
  for(let F=0;F<full;F++){
   let ok=true;
   for(let i=0;i<k;i++)if((F>>i&1)&&V[i]!==rev[V[i]])ok=false;
   for(const [p,[i,j]] of P.entries()){
    for(let a=0;a<=((F>>i)&1);a++)for(let b=0;b<=((F>>j)&1);b++){
     const at=(u,v)=>u===v?0:u?A[p]:B[p];
     if(at(a,b)!==at(1-a,1-b))ok=false;
    }
   }
   if(ok!==((F&C)===F)) throw Error("matching branch class");
   comparisons++;
  }
  for(let c=0;c<=k;c++)if((C&((1<<c)-1))===((1<<c)-1))W[c]++;
 }
 function fill(i){
  if(i<P.length){
   for(let a=0;a<q;a++)for(let b=0;b<q;b++){A[i]=a;B[i]=b;fill(i+1);}
  }else if(i<P.length+k){for(let a=0;a<q;a++){V[i-P.length]=a;fill(i+1);}}else test();
 }
 fill(0);
 const U=Array(k+1).fill(0), bin=(a,b)=>{let z=1;for(let i=1;i<=b;i++)z=z*(a+1-i)/i;return z;};
 for(let c=0;c<=k;c++){
  let total=0;
  for(let mask=0;mask<1<<(2*P.length);mask++){
   let a=0,ok=true;
   for(let p=0;p<P.length;p++){
    const x=mask>>(2*p)&1,y=mask>>(2*p+1)&1;
    if(P[p][0]<c){if(x!==y){ok=false;break;}a+=x;}else a+=x+y;
   }
   if(!ok)continue;
   for(let F=1;F<(1<<k)-1;F++){
    const closed=P.every(([i,j],p)=>{const a=(F>>i)&1,b=(F>>j)&1;return a===b||!((mask>>(2*p+(b?1:0)))&1);});
    if(closed){ok=false;break;}
   }
   if(ok)total+=(q-1)**a;
  }
  U[c]=total*f**c*q**(k-c);
  if(U[c]!==W[c])throw Error("forced clean");
 }
 for(let c=0;c<=k;c++){
  let n=0;for(let j=0;j<=k-c;j++)n+=(-1)**j*bin(k-c,j)*U[c+j];
  if(n*bin(k,c)!==h[c])throw Error("inversion");
 }
 return {k,rev,h,checked,comparisons};
}
const out=[[2,[1,0]],[3,[1,0]],[4,[1,0]],[2,[0,2,1]],[3,[0,2,1]],[3,[0,1,2]]].map(([k,r])=>hist(k,r));
console.log(out);
```
