# The whole nonwrapping upper selector wheel has a remainder law

Extend [the top-two divisor rule](https://github.com/eliottcassidy2000/math/blob/bd1d30a9c1cb515da3eea53e09d6511d646f8ac5/research/erdos-gilbreath-top-wheel-divisor-parity.md). In its \(r\)-selector template, take any prime \(2r<p\le3r+2\) with \(p\nmid m\). Write \(p=3k+\delta\), \(\delta=1,2\), \(e=r-k\ge0\), and \(t=\|d/(3m)\|_p\). For \(t>0\) write \(r=qt+s\), \(0\le s<t\). Then a mask covers the entire wheel (so this displacement is bad for the full family) **if and only if**
\[
 t=0,\qquad
 \text{or }[q\text{ even and }s\le2e],\qquad
 \text{or }[q\text{ odd and }t+s\le2e].
\]
The \(e=0\) case is exactly the old rule \(2t\mid r\). This now evaluates every prime in the upper third of the nontrivial wheel range with no matching search. For any fixed \(e\), the number of bad displacement residues is \(O_{e,\epsilon}(r^\epsilon)\) for every \(\epsilon>0\): the even-quotient cases divide one of \(r,r-1,\ldots,r-2e\), and the odd cases have \(t\le2e\). The leading prime problem is not addressed.

## Why the extra anchors remove two endpoint strips

Apply the affine coordinate from the top-wheel proof, \(x\mapsto(x/m-2)/3\). The selector owners are \(J=[0,r-1]\), their two target options are \(\pm t\) from the owner. For \(\delta=1\) the anchors are intervals of residues \([k,k+r]\), \([2k,2k+r]\); for \(\delta=2\) they are \([k,k+r]\), \([2k+1,2k+1+r]\). They cover \([k,p-1]\) and wrap to \([0,e-1]\). Thus the holes are precisely \(H=[e,k-1]=[e,r-e-1]\), a symmetrically trimmed owner interval. Since \(p>2r\), a wrapped step of size \(p-t\) is too long to connect any owner and hole. The possible edges are exactly ordinary steps \(\pm t\).

A wheel cover amounts to an injective assignment of the holes to neighboring owners; unused owners select arbitrarily. In each residue class modulo \(t\) the owners form a path, and the holes form a contiguous subpath. If some owner lies outside that subpath, shift every hole one edge toward a missing end, giving a matching. Otherwise the entire path must be matched by adjacent swaps, possible exactly when its length is even. This proves that the only obstruction is a complete odd path with no endpoint trimmed.

For \(t\le e\) every path has its first endpoint trimmed and the formula always holds. Otherwise the path lengths are \(q+1\) in residues \(0,\ldots,s-1\) and \(q\) in residues \(s,\ldots,t-1\) (empty paths need no matching). The marked endpoint residues are intervals \([0,e-1]\) and \([s-e,s-1]\) cyclically modulo \(t\). If \(q\) is even, the odd paths are precisely the first \(s\) classes, and both end strips cover them exactly when \(s\le2e\). If \(q\) is odd, the odd paths occupy the remaining \(t-s\) classes. To cover them one needs the wrap of the last endpoint strip and the first endpoint strip to meet inside that complementary interval. The exact condition is \(t+s\le2e\). This also handles \(s=0\). No hidden choice of relative signs remains.

## Replay

A direct augmenting-path test verifies the formula at 250,432 distinct folded displacement residues for \(2\le r\le150\), every prime \(2r<p\le3r+2\). The numerical test works in normalized coordinates and independently matches the holes, not just the quotient/remainder formula.
~~~js
let checks=0;
const prime=p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p>1;};
for(let r=2;r<=150;r++)for(let p=2*r+1;p<=3*r+2;p++)if(prime(p)){
  const k=Math.floor(p/3),e=r-k;
  if(e<0||e>=k)continue;
  for(let t=0;t<=Math.floor(p/2);t++){
    const holes=Array.from({length:k-e},(_,i)=>i+e),match=new Map();
    function dfs(b,seen){
      for(const a0 of [b+t,b-t]){
        const a=(a0+p)%p;
        if(a>=r||seen.has(a))continue;
        seen.add(a);
        if(!match.has(a)||dfs(match.get(a),seen)){match.set(a,b);return true;}
      }
      return false;
    }
    const truth=holes.every(b=>dfs(b,new Set()));
    const q=t?Math.floor(r/t):0,s=t?r%t:0;
    if(truth!==(t===0||(q%2===0?s<=2*e:t+s<=2*e)))throw Error([r,p,e,t]);
    checks++;
  }
}
console.log(checks);
~~~

Archive cues: [the wide omitted-cross graph](https://github.com/eliottcassidy2000/math/blob/0b80b06763dbf1d264ac0badd81858f8aaece484/research/erdos600-wide-omitted-crosses-sharp-three-pair-gap.md) suggests stripping common endpoint marks before pricing the residual graph; [the two-axis Toda/Cayley report](https://github.com/eliottcassidy2000/math/blob/c4e837847694e7ae4283a45ebdc718db623ccb7a/research/beal-cayley-zeta-blind-p-primary-jacobian-jets.md) suggests looking at reciprocal pairs and exceptional fixed reports; [unsigned versus retimed guard placement](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md) suggests distinguishing a placement from its length. These are design analogies rather than inputs.
