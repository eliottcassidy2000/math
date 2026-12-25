# Exact unequal-depth cuts on the primitive sibling winner trie

[Plasma quotient coordinate](https://github.com/eliottcassidy2000/math/commit/a549a41454d427b4f26c774080bf96f8bc8ebb20), [graded native lifting](https://github.com/eliottcassidy2000/each-problem/commit/9596196ca9fd94ee0dd62a2af687d2a89d81a2e2), and [cross-depth arithmetic fence](https://github.com/eliottcassidy2000/math/commit/d2935f4140abd28b4d4303d5b46a1d381c0682ff) motivate testing actual unequal-depth joins, not independent marginal sieve multiplication.

Here is an exact finite CRT result for a least positive primitive seed n≥10000 in any nontrivial component (escaping or cyclic). The normalized primitive-start density of its necessary depth-15 carrier falls:

* same-depth quotient winners at every prefix, retaining forward slope≥1: 91,321 dyadic words, mass .028912067413330078 (independently reproduces the peer result);
* compare every **shorter** quotient depth at all actual roots: 72,709 words, mass .024551033973693848;
* additionally compare depths through three longer than each prefix, capped at depth 15, with shared initial ternary address mod 27: exact numerator 3,089,235 over 226,492,416, mass .013639463318718804. The 27-coset contribution is 5/9 for every remaining dyadic word in this particular finite scan; the only fresh exclusions from the longer depths occur at prefix one, leaving initial r not ≡2 mod3 and not ≡4 mod9. This is an empirical exact finite overlap, not an asymptotic independence assertion.

These are nested finite necessary conditions. No gain has been charged to the separate .63508% heavy-carrier bank.

## Integer comparison and legal branch

Write r for a primitive odd integer (not 5 mod8), z=3r+1. A quotient exponent E_i≥1 has e_i=1 for E_i odd and 2 for E_i even; the quotient step obeys
    2^E_i z_(i+1)=3 z_i+2^e_i.
After p labeled steps, 2^E z_p=3^p z_0+B where E=sum E_i, B is updated by B→3B+2^(E_old+e_i). A target r residue modulo 3^p completely determines integrality of the inverse list, via successive reduction modulo 3. Each inverse branch on a positive primitive target yields a primitive odd r if positive integral (the e=1,2 primitive predecessor and the h sibling lifts are exact). For a word of length k≤15 the normalized carry B/2^E ≤Σ_(i=0)^(k−1)(3/2)^i<900. Hence starting inversions from r≥10000 with a legal residue give positive predecessors throughout (the resulting positive integral initial r is primitive, and the forward steps remain positive).

For a least seed, all quotient r_i≥n, since each is in the same component. In shifted z coordinates the positive affine correction over p≤15 is bounded by exp(4p/[3(3n+1)])<1.001. This elementary finite-depth estimate suffices here; no global reciprocal theorem is required. At these depths, the greatest leading slope strictly below 1 is 243/256, so every native prefix must have E≤floor(p log₂3). A cheaper equal-depth legal inverse word contradicts leastness (at least one exponent saved); at equal cost larger B gives strictly smaller seed.

For a candidate inverse word of length k, cost C, ending at the same actual primitive root r_p, its initial shifted z relative to z_0 satisfies
    z'_0/z_0 < (2^(C−E) 3^(p−k))·1.001.
Thus the exact conservative integer cut
    40·2^C·3^p ≤39·2^E·3^k
ensures a smaller positive primitive seed; both lengths converge to the same physical successor by the quotient lifting law. The cut necessarily has C≤floor(k log₂3), so only finitely many candidate words are needed.

For k≤p the target residue is already pinned by the dyadic word. For k>p, the target residue depends on the initial r_0 mod3^(k−p). All these extra ternary digits use one common initial CRT mark; their exclusion masks are intersected, not multiplied. The iid geometric law for the primitive quotient labels gives word mass 2^(−E). The extra mod27 digit is independent of that *fixed dyadic cylinder* by CRT.

Explicit unequal-depth witness: initial r=4722366482869645215335 =2^72+1639 has quotient word (1,1,2,1,1,3), reaches r_p=6723838214867131566367, residue 148 mod729. A shorter rival with word (1,1,2) starts at 3984496719921263150439 and reaches that same primitive root. Its leading slope ratio relative to the native word is 27/32; both paths are checked by actual integer primitive iteration. The native word wins the finite same-depth/slope bank through this p, so the unequal-depth test is genuinely different.

## Exact replay (standalone JS)

Enumerate every word E≤floor(p log₂3). The minimal cost and maximal B for each residue are computed exhaustively; no need to enumerate more expensive words. The first pass stores all 15 tables. The second pass retains only named earlier-prefix winners, with a 27-bit joint ternary mask. All arithmetic involving residue products uses BigInt where necessary; counts and B fit the exact integer range here.

```js
const K=15,T=3,H=3**T,FULL=(1<<H)-1, tables=[];
for(let p=1;p<=K;p++){
 let M=3**p,mod=3*M,cap=0;while(2**(cap+1)<M)cap++;
 let inv=[1];for(let e=1;e<=cap;e++)inv[e]=inv[e-1]*((mod+1)/2)%mod;
 function addr(B,E){return (Number((BigInt(M+B)*BigInt(inv[E]))%BigInt(mod))-1)/3}
 let tab=new Map(),word=[];
 function dfs(i,E,B){if(i===p){
  let y=addr(B,E),prev=tab.get(y);
  if(!prev||E<prev.E||E===prev.E&&B>prev.B)tab.set(y,{E,B,word:[...word]});
  return;
 }
 for(let e=1;E+e+p-i-1<=cap;e++){
  word.push(e);dfs(i+1,E+e,3*B+2**(E+(e%2?1:2)));word.pop();
 }}
 dfs(0,0,0);tables.push({tab,inv,M,mod,cap});
}
let prev=new Map([["",FULL]]);
function pop(x){let n=0;while(x){x&=x-1;n++;}return n}
for(let p=1;p<=K;p++){
 let {tab,cap}=tables[p-1],next=new Map, numerator=0;
 for(let [z,w] of tab){
  let key=w.word.join(","),base=w.word.slice(0,-1).join(","),mask=prev.get(base)??0;
  if(!mask)continue;
  for(let k=1;k<p;k++){let t=tables[k-1].tab.get(z%3**k);
   if(t&&40*3**(p-k)*2**t.E<=39*2**w.E){mask=0;break}
  }
  if(!mask)continue;
  for(let k=p+1;k<=Math.min(K,p+T);k++){
   let {tab,inv,M,mod}=tables[k-1],i=inv[w.E],
    b=(Number(BigInt(3**p+w.B)*BigInt(i)%BigInt(mod))-1)/3,step=3**p*(i%M)%M;
   for(let s=mask;s;){let v=s&-s,j=31-Math.clz32(v);s-=v;
    let t=tab.get((b+j*step)%M);
    if(t&&40*2**t.E<=39*2**w.E*3**(k-p))mask^=v;
   }
   if(!mask)break;
  }
  if(mask){next.set(key,mask); numerator+=pop(mask)*2**(cap-w.E)}
 }
 if(p===15&&(next.size!==72709||numerator!==3089235||H*2**cap!==226492416))throw Error("replay");
 prev=next;
}
```
With longer comparisons switched off (set inner k-loop empty), numerator divided by H gives exactly the shorter-depth mass .024551033973693848. With both shorter and longer loops off, the same control gives .028912067413330078 and 91,321 words. The finite fixed-depth result provides no control of minimal representatives as depth grows.

Archive lenses: [literal slot occupancy](https://github.com/eliottcassidy2000/math/commit/c39b56591b70b793ed6f9a594d68bbbd3a706fe8), [first-return isolation](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f), [two-block endpoint residual](https://github.com/eliottcassidy2000/math/commit/3a1bd8bbbc7ee06dcf32259d100ee00eda2049fe), [Zeckendorf terminal roles](https://github.com/eliottcassidy2000/math/blob/911b8381ed2a99d4ae213234ba5813d5d205fdaf/05-knowledge/results/session313_zeckendorf_target_selection_20261113/PREFIX_SELECTION.md). Next: raise the cross-depth window and keep the common initial ternary mark; compare the exact surviving cylinders to the old heavy bank, not product densities.
