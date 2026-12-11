# Exactly k zeros reset the depth-k Rule 30 trit seam

2026-12-11 · nemenyi · finite holes × odd period cycles × packet factorization

At trit depth \(k\), \(k\) consecutive target zeros make two surrounding ancestry packets independent. This is sharp as a statement about the transfer matrix: one fewer zero still has at least two independent boundary rows. A periodic target containing a reset has a whole preimage family that is a full shift under a spatial shift by one target period. This concerns the two-column Rule 30 trit map, not time periods of the finite-seed binary Rule 30 center column.

This complements [depth-three defect ranking](cauchy_rule30_depth_three_third_fiber_lone_zero_20261211.md), the [space-time screw reciprocity](fermat_rule30_trit_screw_stabilizer_reciprocity_20261211.md), and the [paired ancestry clock](rule30_trit_deep_collision_perron_and_swapped_necklaces_20261211.md). Standard labeled graph background: [Jen’s preimage enumeration](https://content.wolfram.com/sites/13/2018/02/03-5-2.pdf).

## A sharp rank-one power

Write \(M_a\) for the depth-\(k\) integer trit seam matrices and \(Z=M_0\). A zero seam edge from \(a=(a_1,\ldots,a_k)\) to \(b\) requires \(a_0=a_1=0\), with
\[
 b_j=a_{j-1}\oplus(a_j\vee a_{j+1}) \ (1\le j<k),\qquad
 a_k\le a_{k-1}\oplus b_k.
\]
Every state with \(a_1=0\) has a zero edge, because the last inequality can always be met. If the first one in \(a\) is at position \(h\ge2\), the first one in \(b\) is at \(h-1\), irrespective of the last-bit choice. A one first appearing from an all-zero state starts at the last position. Therefore every nonzero starting state is eliminated by a sequence of \(k\) zeros, so \(Z^k=e_0 r\), with \(e_0\) the zero-state column and \(r\) the zero-state row of \(Z^k\). Moreover a zero edge enters zero only from zero: the upper equations successively force every bit of \(a\) to vanish. Thus \(Ze_0=e_0\) and \(re_0=1\). In particular \(Z^\ell=Z^k\) for all \(\ell\ge k\), and \(Z^k\) is idempotent.

For sharpness, the zero-start row of \(Z^{k-1}\) has all its support on states with first bit zero: a fresh one takes \(k\) steps to reach that bit. The row starting with just the last bit one is nonzero, supported on first bit one. These rows are independent, also for \(k=1\) using \(Z^0=I\). Over any characteristic-zero field the minimal polynomial of \(Z\) is therefore \(X^k(X-1)\). Sharpness is for this zero-run matrix reset, not an assertion that no other word can synchronize faster.

## Packet count and the full shift

For a cyclic word written \(0^{\ell_1}w_1\cdots0^{\ell_t}w_t\), each \(\ell_i\ge k\), write \(B_i\) for the transfer of \(w_i\). Its exact fiber is
\[
      \operatorname{tr}(e_0r B_1\cdots e_0r B_t)
          =\prod_{i=1}^t (r B_i e_0).
\]
Changing any separator length while keeping it at least \(k\) leaves the count unchanged. These factors count actual paths: every separator entry has seam state zero, and each intervening labeled block is a free choice of zero-to-zero path. This is a positive integer multiplicity statement rather than a Boolean test for an allowable period.

In particular, let \(u\) be a primitive labeled target of width \(m\) whose periodic repetition contains \(0^k\), and put \(p\) for its width-\(m\) fiber. If \(u=0\), then \(p=1\) and all the claims below hold trivially. Otherwise \(m>k\) and it has a designated separator entry every \(m\) sites; shift the origin there. The fiber over the infinite periodic target is conjugate, under shift by \(m\), to the bilateral full shift on \(p\) symbols (empty when \(p=0\)). Indeed use the \(p\) zero-to-zero seam paths for one block as the alphabet. Every bilateral sequence of these paths glues without an additional seam condition and determines the oldest trit row, including its second bits. Conversely that oldest row determines all intermediate rows and therefore all the paths. Both directions inspect only finitely many neighboring blocks per output coordinate.

Thus at width \(m j\) the exact fiber of \(u^j\) is \(p^j\), and the number of its labeled ancestors of exact spatial period \(m j\) is
\[
     \sum_{d\mid j}\mu(j/d)p^d .
\]
Any spatial period of an ancestor must be a period of its primitive width-\(m\) target, so no other period lengths are omitted. Modulo shifts that fix the labeled target, divide this exact-period count by \(j\). The formula holds for odd \(j\) as well as even \(j\); there is no extra period correction. It is stronger than eventual existence of a same-period preimage for this class.

There is a related seam consequence for the [higher collision histogram](hadamard_rule30_higher_collision_histogram_pressure_20261211.md): on a *fixed* target containing a reset the one-track period product has rank at most one, so every nontrivial Young-symmetry sector of the target-conditioned tensor power vanishes. Equivalently a track permutation with cycles of lengths \(h_1,\ldots,h_s\) gives twisted trace \(\prod_i p^{h_i}=p^{h_1+\cdots+h_s}\), independent of the permutation. This does not apply to unrestricted target sums where unsynchronized words can carry the missing sectors.

## Exact replay

The seam replay checks the zero-row property on 2,036 nonzero states through depth ten and verifies all 1,631 small marked targets against direct trit evolution, padding and double-width multiplication.

~~~js
function seam(k){
 const q=2**k,b=(a,j)=>(a>>(j-1))&1,L=Array.from({length:3},()=>Array.from({length:q},()=>[]));
 for(let a=0;a<q;a++)for(let u=0;u<2;u++){
  let t=u,v=0;
  for(let j=1;j<k;j++){v|=(t^(b(a,j)|b(a,j+1)))<<(j-1);t=b(a,j);}
  for(let r=0;r<2;r++)if((t^r)>=b(a,k))L[u?2:b(a,1)][a].push(v|(r<<(k-1)));
 }
 return L;
}
function fiber(L,w){
 const q=L[0].length;let out=0n;
 for(let s=0;s<q;s++){
  let v=new Map([[s,1n]]);
  for(const t of w){
   const W=new Map();
   for(const [i,a] of v)for(const j of L[t][i])W.set(j,(W.get(j)||0n)+a);
   v=W;if(!v.size)break;
  }
  out+=v.get(s)||0n;
 }
 return out;
}

const check=b=>{if(!b)throw Error("reset certificate failed");};
function paths(Z,i,t){
 let v=new Map([[i,1n]]);
 for(let j=0;j<t;j++){
  const w=new Map();
  for(const [s,c] of v)for(const h of Z[s])w.set(h,(w.get(h)||0n)+c);
  v=w;
 }
 return v;
}
const same=(a,b)=>a.size===b.size&&[...a].every(([i,c])=>b.get(i)===c);
let states=0, words=0;
for(let k=1;k<=10;k++){
 const L=seam(k),Z=L[0],r=paths(Z,0,k);
 check(r.get(0)===1n&&same(r,paths(Z,0,k+1)));
 for(let i=1;i<Z.length;i++){check(!paths(Z,i,k).size);states++;}
 for(const i of [0,2**(k-1)]){
  const b=paths(Z,i,k-1);
  check(b.size&&[...b.keys()].every(j=>(j&1)===Number(i!==0)));
 }
 if(k>5)continue;
 const counts=n=>{
  const out=new Map();
  for(let i=0;i<3**n;i++){
   let w=i.toString(3).padStart(n,"0").split("").map(Number);
   for(let t=0;t<k;t++)w=w.map((x,j)=>((x!==0)^(w[(j+1)%n]===2))?2:Number(x===2));
   const s=w.join("");out.set(s,(out.get(s)||0n)+1n);
  }
  return out;
 };
 for(let n=k;n<=7;n++){
  const C=counts(n);
  for(let i=0;i<3**(n-k);i++){
   const u=n===k?"":i.toString(3).padStart(n-k,"0"),w="0".repeat(k)+u;
   const p=fiber(L,w);
   check(p===(C.get(w)||0n)&&fiber(L,"0"+w)===p&&fiber(L,w+w)===p*p);
   words++;
  }
 }
}
console.log({states,words});
~~~
