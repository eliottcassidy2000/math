# Three arc states recover the five synchronized Fermat clocks

Build on [Fermat's mixed-prime palette](https://github.com/eliottcassidy2000/math/commit/c04ec6af0e5c458e10c177eec467aabb8a2ac95d): the neutral graph already identified the coordinate fibers, but many different mixed colorings remained. The three-state construction below keeps **exactly** translations and a single common doubling phase. The phase chart and prime-degree reduction came from an independent background research pass; the refinements here recover the doubling **generator** from the chart's intrinsic permutation group after only a basepoint mark, and prove compatibility on every multicoordinate face.

Let \(q_i=2^{2^i}+1\) for \(0\le i\le4\). These are the five known Fermat primes. Put \(G=\prod_i\mathbb F_{q_i}\), and use the palette \(\{0,+,-\}\) with reversal fixing 0 and exchanging \(+,-\). No test on any putative next Fermat prime is assumed.

## An explicit coloring

The order of 2 in coordinate \(i\) is \(L_i=2^{i+1}\), since \(2^{2^i}\equiv-1\bmod q_i\). Choose one representative for each orbit of \(\langle2\rangle\) on the nonzero elements of each field; the least positive element works. For \(d_i\ne0\) let \(t_i(d_i)\in\mathbb Z/L_i\) be the phase relative to this representative.

For two distinct vertices \(x,y\), put \(d=y-x\). Color it neutral if \(d\) has one nonzero coordinate. Otherwise take the first two nonzero indices \(i<j\), and use \(+\) precisely when
\[
 (t_i(d_i)-t_j(d_j))\bmod L_i\ \in\ \{0,\ldots,L_i/2-1\}.
\]
Use \(−\) otherwise. Translation obviously preserves the chart, and simultaneous doubling adds 1 to both phases. Negation adds \(L_i/2\) at the lower index and \(L_j/2\equiv0\bmod L_i\) at the higher, so it swaps the signs. Two states with reversal a swap are impossible for a translation- and doubling-invariant orientation on this vertex set: on a pure-coordinate difference its negative is already a power of doubling, so some reversal-fixed state is forced. Thus three states are minimal for this reversible, nonneutral orientation convention.

## Rigidity

**Recovering coordinates without marks.** Every maximal neutral clique is a full coordinate fiber: a vertex adjacent neutrally to both endpoints of a neutral edge must lie in that edge's direction. The five sizes differ, identifying the five directions. A color-preserving permutation respects each direction, so its \(i\)-th output is unchanged on paths using only other directions. It is therefore a product of coordinate permutations \(\phi_i\).

**Each coordinate permutation is affine.** For any \(i<j\), look at only support \(\{i,j\}\). Freeze two different input values in coordinate \(j\). The resulting condition on the \(i\)-coordinate is a nonconstant two-color relation on distinct ordered pairs, depending on their difference phase through a half-window. After applying \(\phi_j\), the frozen phase may change. Multiplying the output of \(\phi_i\) by an appropriate power of 2 shifts its phase back, making the corrected permutation an automorphism of the original two-color relation on \(\mathbb F_{q_i}\). The same argument with the lower coordinate frozen works on \(j\): phase at the upper coordinate is reduced modulo \(L_i\), and any shift modulo \(L_i\) can be compensated by a power of 2.

The automorphism group of each such frozen relation contains the translations and is not doubly transitive because the relation is nonconstant on distinct ordered pairs. By [Burnside's prime-degree theorem](https://arxiv.org/abs/math/0310200), it is solvable. The standard solvable primitive-group argument puts it inside the affine group for the given translations: a minimal normal subgroup is abelian, primitive transitivity makes it regular, and in prime degree it has order \(q_i\). Its normalizer is affine and has a unique Sylow \(q_i\)-subgroup, necessarily the original translations. Thus the corrected \(\phi_i\), and then \(\phi_i\) itself, is affine.

**The multipliers synchronize.** Remove translations and write the coordinate multipliers as \(a_i\). For nonzero \(d\), the shift \(\delta_i(d)=t_i(a_i d)-t_i(d)\) is constant on each doubling orbit. Freeze the two orbits in a support \(\{i,j\}\) and vary the lower phase through every residue. The consecutive half-window has trivial rotational stabilizer, so \(\delta_i(d_i)=\delta_j(d_j)\pmod{L_i}\) for every choice of orbits. In particular each coordinate has a constant shift parity across *all* its nonzero values, using any other retained coordinate.

This forces \(a_i\in H_i=\langle2\rangle\). Otherwise, because \(\mathbb F_{q_i}^{\times}\) is a cyclic 2-group, the coset order \(u\) of \(a_i\) modulo \(H_i\) is even and \(a_i^u\) is an odd power of 2. To see the latter, in a primitive-generator exponent the coset order exactly raises the 2-adic valuation of the exponent to that of the index of \(H_i\). But composing a constant-parity shift \(u\) times gives an even shift, a contradiction. Thus \(a_i=2^{s_i}\); the pair constraints imply \(s_i\equiv s_j\bmod L_i\) for \(i<j\). In fact the pairs meeting the largest coordinate alone suffice for the rigidity argument.

It follows that the exact color-preserving group is
\[
 \operatorname{Aut}=G\rtimes\langle 2\rangle,\qquad x\longmapsto b+2^s x,\quad s\bmod32.
\]
The \(2\cdot4\cdot8\cdot16\cdot32=32{,}768\) coordinatewise phase choices reduce to precisely 32. If a simultaneous exchange of \(+\) and \(−\) is permitted, all additional automorphisms are obtained by composing a color-preserving one with negation. The scalar \(-1\) is not a common doubling power on two different coordinates.

## One basepoint gives the canonical clock, compatible with deletion

The odd-order elements of the color-preserving automorphism group are precisely the translations: the quotient by translations has order 32, while the translation group has odd order. This recognizes translations without their original names. They act regularly, so the chart determines the intrinsic ternary torsor operation: the unique translation sending \(y\) to \(x\), applied to \(z\), gives \(x-y+z\).

Mark a vertex \(o\), but no direction, generator, or second vertex. There is exactly one automorphism \(g_o\) that fixes \(o\) and satisfies
\[
 g_o\,\tau\,g_o^{-1}=\tau^2
 \quad\text{for every intrinsic translation }\tau.
\]
Existence is multiplication by 2 about \(o\). For uniqueness, the quotient of any two candidates centralizes the regular translation group, so is itself a translation, and fixes \(o\), hence is the identity. This selects the actual doubling generator, not just an order-32 cyclic subgroup. Equivalently, without choosing a global basepoint the chart recognizes the operation \((o,x)\mapsto2x-o\). The stabilizer is not being given an arbitrary orientation or generator.

Every coordinate face obtained by holding complementary coordinates constant is the same chart on its retained indices. With at least two retained coordinates the same proof applies verbatim, with the common phase of order \(L_{\max I}\). The intrinsic clock of any marked face is the restriction of the ambient clock about the same point. On faces through the ambient basepoint the restriction map on stabilizers is reduction of the exponent modulo \(L_{\max I}\). A single coordinate in isolation is entirely neutral. On every fiber of size at least five its isolated symmetric group is larger and does not recover the inherited clock. The 3-point fiber is the accidental exception: its symmetric group is already its affine group, and its marked nonidentity stabilizer element is doubling. The ambient torsor tells us what the restriction is on every fiber. No absolute shtuka or characteristic-zero lift is built here.

Archive prompts: [the March circulant cycle calculation](https://github.com/eliottcassidy2000/math/commit/10f6b680a0096408274519c504a689d047642fd0) suggested distinguishing the generator from its orbit; [the March fractal precision codec](https://github.com/eliottcassidy2000/math/commit/e5a4bedd151df8791964c688327641680d8e4fc9) suggested verifying deletion that preserves the same read rather than refitting it at every level; [the protected translation observer](https://github.com/eliottcassidy2000/math/commit/ba82adb84263d0bd7dae89c932bf4560942364e5) suggested finding the underlying translations before asking which clock survives.

## Exact replay

No full product is materialized. Check phase identities on 65,814 values and the odd coset exponent at all 65,752 outsiders; check all 26 retained index sets of size at least two; and exhaust all 720 coordinate-permutation pairs on the \(3\times5\) face, finding 60 color-preserving and 60 sign-exchanging symmetries. The full-product statement uses the proof, not enumeration of automorphisms.

```js
const p=[3,5,17,257,65537], rg=n=>Array.from({length:n},(_,i)=>i);
const mod=(n,m)=>(n%m+m)%m, eq=(a,b)=>{if(a!==b)throw Error(a+" != "+b)};
function pow(a,k,m){let z=1;for(;k;k>>=1,a=a*a%m)if(k&1)z=z*a%m;return z}
function phase(q){
 const H=[];let a=1;do{H.push(a);a=2*a%q}while(a!==1);
 const T=new Int32Array(q).fill(-1);
 for(let s=1;s<q;s++)if(T[s]===-1)H.forEach((h,i)=>T[s*h%q]=i);
 return [H,T];
}
const data=p.map(phase), L=data.map(x=>x[0].length);
let sites=0,outside=0;
for(let j=0;j<p.length;j++){
 const q=p[j],[H,T]=data[j],l=L[j],S=new Set(H);
 eq(l,2**(j+1));eq(H[l/2],q-1);
 for(let d=2;d*d<=q;d++)if(q%d===0)throw Error("not prime");
 for(let x=1;x<q;x++){
  eq(T[2*x%q],(T[x]+1)%l);eq(T[q-x],(T[x]+l/2)%l);sites++;
  if(!S.has(x)){
   let u=1;while(!S.has(pow(x,u,q)))u*=2;
   if(u<2 || T[pow(x,u,q)]%2!==1)throw Error("parity");
   outside++;
  }
 }
}
function col(d,ix){
 const nz=ix.filter(i=>d[i]);
 if(nz.length<2)return 0;
 const [i,j]=nz;
 return mod(data[i][1][d[i]]-data[j][1][d[j]],L[i])<L[i]/2?1:-1;
}
function* permutations(a){
 if(a.length===0){yield [];return}
 for(let i=0;i<a.length;i++)for(const b of permutations(a.filter((_,j)=>j!==i)))yield[a[i],...b];
}
const V=rg(3).flatMap(x=>rg(5).map(y=>[x,y])), E=[];
for(let u=0;u<V.length;u++)for(let v=u+1;v<V.length;v++){
 const [x,y]=V[u],[a,b]=V[v]; E.push([u,v,col([mod(a-x,3),mod(b-y,5)],[0,1])]);
}
let aut=0,anti=0;
for(const P of permutations(rg(3)))for(const Q of permutations(rg(5))){
 const f=V.map(([a,b])=>[P[a],Q[b]]);
 const match=sgn=>E.every(([i,j,z])=>col(f[j].map((y,k)=>mod(y-f[i][k],p[k])),[0,1])===sgn*z);
 if(match(1))aut++;
 if(match(-1))anti++;
}
eq(aut,60);eq(anti,60);
let faces=0,total=0;
for(let s=1;s<32;s++){
 const J=rg(5).filter(i=>s>>i&1);if(J.length<2)continue;
 ++faces;const top=J.at(-1);
 let good=0;function rec(a){
  if(a.length===J.length){if(a.every((v,k)=>a.at(-1)%L[J[k]]===v))good++;return;}
  for(let x=0;x<L[J[a.length]];x++)rec([...a,x]);
 }rec([]);eq(good,L[top]);if(s===31)total=good;
}
eq(faces,26);eq(total,32);eq(sites,65814);
console.log({sites,outside,aut,anti,faces,total});
```
