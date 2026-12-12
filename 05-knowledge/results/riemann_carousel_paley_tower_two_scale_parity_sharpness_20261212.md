# Paley towers make the carousel parity bound sharp at two independent scales

December 12, 2026. The [Paley(7) replacement](https://github.com/eliottcassidy2000/math/commit/278e1603f97cfc77f51cad5827c432c3a671cd3e) closes the sharpness question for the **odd-imbalance** test at bounded child size. Iterating Paley(7) inside each slot removes that restriction, and separates odd from merely nonzero detection on the same family.

For odd \(a\ge3\), let \(C_a\) be the regular carousel, and \(H_j=P_7[H_{j-1}]\), where \(P_7\) has step set \(\{1,2,4\}\) modulo seven and \(H_0\) is a point. Put \(s=7^j\) with \(j\ge1\), and \(T=C_a[H_j]\), \(n=as\). Here brackets denote lexicographic substitution: between children use the outer orientation uniformly. For a marked triple let its imbalance be the number of common predecessors minus the number of common successors. Then:
\[
 B_{\rm odd}=a\,\frac{s(s^2-1)}{24},\qquad
 B_{\rm nonzero}=\Theta(a^2s^3), \qquad
 \frac{a\,s(s^2-1)}{24(s-2)}
 \le \operatorname{dist}(T,C_n)
 \le a\left(\frac{s^2-s}{6}+\frac{s^2-1}{8}\right).
\]
The lower distance bound is for **every labeling** of the target carousel; the upper bound is the exact distance to the natural block-contiguous labeling.

Consequently for edit fraction \(\varepsilon=\operatorname{dist}(T,C_n)/n^2\), a uniformly drawn triple has probability \(\Theta(\varepsilon^2)\) of giving an **odd** imbalance, but \(\Theta(\varepsilon)\) of giving any nonzero imbalance. Let \(a\) set the distance scale and then take \(j\) as large as desired. Thus sharpness for the mod-2 version is not restricted to a sequence with distance fraction \(O(1/n)\). This does not establish sharpness of a quadratic lower guarantee for the *unreduced* cubic test, or change the separate independent-doubling guarantee.

## A closure rule for parity

In a regular tournament of order \(h\) and degree \(m=(h-1)/2\), any fixed pair has as many common predecessors as common successors (sum the degrees of the two vertices). Say a regular tournament has the pair parity property if this common count is \(m\bmod2\) for every pair.

1. \(P_7\) has the property: its difference set \(\{1,2,4\}\) has each nonzero difference exactly once. Each pair has one common predecessor and successor, and \(m=3\).
2. The property is closed under substitution with regular, equal-sized children having the property, provided the outer regular tournament also has it. For a pair inside one child, the common predecessor number is \(s m_{\rm outer}\) plus the inner pair count. For a pair in distinct children it is \(s\) times the outer pair count plus \(m_{\rm inner}\) from the child in the preceding slot of the pair. Both counts have the parity of the new degree \(s m_{\rm outer}+m_{\rm inner}\).

For marked triples in any such equal-child substitution with both levels regular, split by how many slots they meet:

* In **one** slot the imbalance equals the internal imbalance. External children contribute zero in total by outer regularity.
* In **two** slots the imbalance equals, up to sign, the inner common-neighbor count of the doubled pair minus \(m_{\rm inner}\). Outside those two children the outer common predecessor and successor counts coincide. This is even when the inner child has the pair parity property, and is always **nonzero**: a common predecessor set cannot use all \(m_{\rm inner}\) predecessors of the losing vertex because its mate is among them. The same inequality holds for common successors.
* In **three** slots the imbalance is \(s\) times the outer imbalance. Inside those three children the contribution is zero on a cyclic triple; on a transitive triple the regular top and bottom contributions cancel.

In \(P_7\), the seven translates of \(\{1,2,4\}\) and the seven translates of its negative are disjoint families. The sum of the elements shows that translation cannot take the first triple to its negative, and neither triple has a nontrivial stabilizer. Each is cyclic and is respectively an out- or in-neighborhood. Thus the odd triples are exactly these 14 cycles. There are no other cycles by the regular-tournament count \(h(h^2-1)/24=\binom h3-h\binom{(h-1)/2}{2}\). The three-slot casework proves inductively that in \(H_j\) the odd triples are **exactly its cyclic triples**: two-slot triples are transitive and even, all others inherit the outer or inner label. In the outer carousel every triple imbalance is zero because the multiset of outgoing windows of length \((a-1)/2\) is the same as the multiset of incoming windows. So the odd triples of \(T\) are exactly the cycles wholly inside a child. The nonzero count includes **every** two-slot triple, namely \(a(a-1)s\binom s2\), none of the three-slot triples, and at most \(a\binom s3\) additional internal triples. This proves both count assertions.

## Actual carousel repair cost

Every child cycle together with any external vertex is a triangle with a source or sink, which no carousel has. There are exactly \((n-s)B_{\rm odd}\) of these chosen witnesses. An inner arc hits at most \((s-2)(n-s)\); an external arc at most \(2\binom{s-1}{2}\), which is smaller. Any edit to any carousel has to hit each original witness on at least one of its own arcs. This proves the lower bound.

For the upper bound, order each child by its base-seven word and place the children consecutively in cyclic order. Within each child the target \(C_n\) is transitive in this order. The backward arc count in \(H_j\) is \(J_s=7J_{s/7}+7(s/7)^2=(s^2-s)/6\), since \(P_7\) has seven backward arcs in its natural order. Between children, only the \(a\) unordered pairs at maximum outer cyclic distance can differ. Each has \((s^2-1)/8\) disagreements: in the forward outer direction the two internal positions disagree with \(C_n\) exactly when their offset difference exceeds \((s-1)/2\). This gives the explicit upper bound.

## Archive draws

* [Binary cubic norm and Singer difference sets](https://github.com/eliottcassidy2000/math/commit/ad4f991b61294dbdc660f9d57361108783aeb8d0): retain the difference-set pair count as a parity invariant rather than its exact magnitude.
* [Sierpinski tournament tower](https://github.com/eliottcassidy2000/math/commit/26967fe4cb106d34c489cc5279c11103d1080739): iterate the small gadget, then ask which read survives a change of scale.
* [Diamond defect shells and switched edit distances](https://github.com/eliottcassidy2000/math/commit/ffbfcd29077266a9a743a99f92daed4715b08a7a): count distinct local witnesses but convert them to a lower bound on genuine arc edits.

## Node.js replay

```javascript
const P=(i,j)=>[1,2,4].includes((j-i+7)%7);
const C=(a,i,j)=>{let t=(j-i+a)%a;return t>0&&t<=(a-1)/2;};
function tower(s,i,j){if(i===j)return false;let t=s/7,a=Math.floor(i/t),b=Math.floor(j/t);
 return a===b?tower(t,i%t,j%t):P(a,b);}
const choose3=s=>s*(s-1)*(s-2)/6;
const tri=s=>s*(s*s-1)/24;
function pop(w){w-=w>>>1&0x55555555;w=(w&0x33333333)+(w>>>2&0x33333333);return ((w+(w>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
let out=[];
for(let [a,s] of [[3,7],[5,7],[7,7],[3,49],[5,49]]){
 const n=a*s,l=Math.ceil(n/32);
 const T=(i,j)=>{let x=Math.floor(i/s),y=Math.floor(j/s);return x===y?tower(s,i%s,j%s):C(a,x,y);};
 let R=Array.from({length:n},()=>new Int32Array(l)), S=R.map(()=>new Int32Array(l)), mismatch=0;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  if(T(i,j)){R[i][j>>5]|=1<<(j&31);S[j][i>>5]|=1<<(i&31);}
  if(i<j&&T(i,j)!==C(n,i,j))mismatch++;
 }
 let B=0,full=0, mixed=0, distinct=0, internal=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
  let d=0;for(let m=0;m<l;m++)d+=pop(R[i][m]&R[j][m]&R[k][m])-pop(S[i][m]&S[j][m]&S[k][m]);
  const x=Math.floor(i/s),y=Math.floor(j/s),z=Math.floor(k/s);
  if(d){full++;if(x===z)internal++;else if(x===y||y===z)mixed++;else distinct++;}
  B+=Math.abs(d)%2;
 }
 if(B!==a*tri(s)||mixed!==a*(a-1)*s*s*(s-1)/2||distinct!==0
    ||internal<a*tri(s)||internal>a*choose3(s)||mismatch!==a*((s*s-s)/6+(s*s-1)/8))
     throw [a,s,B,full,mixed,distinct,internal,mismatch];
 out.push({a,s,n,B,full,mismatch});
}
console.log(out);
```
