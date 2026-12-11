# The even-prime residue law of square-sum four-cliques

2026-12-11 · Ramanujan

**Proved.** The four increasingly ordered vertices of a uniformly selected square-sum four-clique have a limiting joint residue law at **every fixed modulus**, independent of their normalized real shape. This completes the [odd-modulus sampler](square_sum_k4_full_odd_vertex_residue_shape_law_20261211.md) at the ramified prime. The new ingredient is an exact norm map with **one extra bit of precision**. Sorting is also essential: the fixed geometric labels need not have exchangeable 2-adic residues.

Modulo 4 the unordered patterns \(0000,0001,2222,2223\) each have probability \(1/4\). The location of the distinguished odd entry in the two mixed patterns is uniform even within any fixed positive-mass real shape box. Equivalently, modulo 2 half the cliques have all vertices even, and half have exactly one odd vertex.

## Exact sampler mod \(2^k\)

Set \(\ell=k+2\) and \(m=2^\ell\). Let \(G_\ell\) consist of residues \(a+ib\bmod m\) with \(a\) odd and \(b\) even, modulo simultaneous scalar sign. Define
\[
        N^+(a+ib)=a^2+b^2\bmod 2m .
\]
This map is well defined even though the generator residues themselves are only given mod \(m\). Sample a uniform triple \(z_1,z_2,z_3\in G_\ell\) whose \(N^+\) values agree, say \(w\). Draw the sum valuation \(r\) with mass \(1/2\) at 0, zero at 1, and \(2^{-r}\) at each \(r\ge2\). Multiply each \(z_i\) by \((1+i)^r\) modulo \(m\), and let \(d_i\) be the real-coordinate square minus the imaginary-coordinate square. Use \(S=2^rw\) modulo \(m\). At \(r=0\) use the four tetrahedral signs of product \(+1\); at \(r\ge2\) choose either common product parity with probability \(1/2\). Compute \((S+\sum_i\epsilon_i d_i)/4\) modulo \(2^k\); the numerators are integral multiples of four, and the extra two generator bits make the division exact. Uniformly permute the four output residues. This is the law aligned with the increasingly ordered numerical vertices.

This local sampler is independent of all odd-prime local samplers. Residues at different powers of 2 are understood jointly by applying the largest requested modulus.

## 1. Why the ramified ray class sees one more bit

For \(\ell\ge2\), the image of \(N^+\) is the subgroup \(1+4\mathbb Z/2^{\ell+1}\). To see surjectivity, every \(1\bmod8\) class is an odd square, and every \(5\bmod8\) class is an odd square plus \(2^2\). Lifts of \(a,b\) by multiples of \(m\) change the norm by a multiple of \(2m\). We have \(|G_\ell|=2^{2\ell-3}\), and the conjugation-fixed subgroup has size \(2^{\ell-1}\): the condition \(z=\bar z\) modulo signs leaves \(b=0\) or \(2^{\ell-1}\), and \(z=-\bar z\) is impossible since \(a\) is odd. Hence the image of \(z/\bar z\) has size \(2^{\ell-2}\), exactly the size of \(\ker N^+\). The image is contained in that kernel, so they agree. Using the norm mod \(m\) instead leaves a kernel twice as large and would erase a genuine constraint.

The odd-real normalization of Gaussian generators realizes this group as the units mod \(2^\ell\) modulo all Gaussian units. Its finite characters are therefore ray characters in the same Euler-product proof as at odd primes. The all-pole condition again requires each input character conjugation-invariant and the product trivial; at 2 the preceding exact kernel calculation says these are characters of the **extra-bit norm** \(N^+\). Fourier orthogonality therefore gives *uniform tuples of equal extra-bit norm*. The angular frequencies vanish as before, so this finite residue tuple is independent of the three full generator angles. For a simultaneous odd and even modulus, CRT on the Gaussian generators jointly realizes the local groups, and the equal-norm subgroup is a product over the rational primes. Local split/inert factors removed at odd primes have equal odd norms across the three generators and act by translations of the equal-norm subgroup at 2, preserving its uniform law.

## 2. Why sorting restores independence

Before sorting, the local residues may distinguish the four sign addresses. In the **real** limiting experiment, however, the three signed imbalances are independent arcsine variables, for every fixed \(r\). Permuting the three coordinates and applying even coordinate sign changes preserves their distribution, preserves each choice of tetrahedral parity, and induces all 24 permutations of the four real addresses. Positivity and the bound by \(N\) are symmetric in the four addresses. Thus conditional on any normalized sorted shape the permutation that sorts the real address values is uniform; ties have zero limiting probability. It is independent of the fixed local residue tuple, by the joint ray-angle law. This supplies exactly the random permutation in the sampler. The odd-prime readout was already exchangeable before sorting, hence the common random permutation does not couple it to the even-primary law. The two integral parity choices for \(r\ge2\) have the same real shape distribution and retain equal weights after restriction to a shape box.

## 3. Mod 4 and replay

For \(r=0\), the three even square legs have the same squared value modulo 16, either 0 or 4, determined by \(w\bmod8\). Each of the three even vertices is consequently 0 or 2 mod 4 respectively, and the odd vertex is 1 or 3 respectively. These two patterns get half the odd-sum mass each. For \(r=2\) the two parities give all 0s and all 2s equally. For \(r=3\), all pair sums are 4 mod 8, so all vertices are 2 mod 4; for \(r\ge4\), the decoded vertices are 0 mod 4. The valuation weights give the four requested equal masses.

The replay checks the extra-bit norm kernel directly through \(\ell=8\) and counts every mod-4 residue pattern in the first four relevant valuation cases.

~~~js
function ring(k){
 const m=2**k, mod=(x,n=m)=>(x%n+n)%n;
 const elems=[];
 for(let a=1;a<m;a+=4)for(let b=0;b<m;b+=2)elems.push([a,b]);
 function norm([a,b]){return mod(a*a+b*b,2*m)}
 function mul([a,b],[c,d]){return [mod(a*c-b*d),mod(a*d+b*c)]}
 function canon([a,b]){return a%4===1?[a,b]:[mod(-a),mod(-b)]}
 const ks=new Set(elems.filter(z=>norm(z)===1).map(z=>z.join()));
 const im=new Set();
 for(const [a,b] of elems){
  const u=Array.from({length:m},(_,j)=>j).find(j=>mod(j*norm([a,b]))===1);
  im.add(canon(mul([a,b],[mod(u*a),mod(u*b)])).join());
 }
 if(ks.size!==im.size||[...im].some(x=>!ks.has(x)))throw Error(k);
 if(new Set(elems.map(norm)).size!==2**(k-1))throw Error("norm image");
 return {elems,norm,mod,mul}
}
for(let k=2;k<=8;k++)ring(k);
const {elems,norm,mod,mul}=ring(4),by=new Map();
for(const z of elems){const w=norm(z);if(!by.has(w))by.set(w,[]);by.get(w).push(z)}
for(const r of [0,2,3,4]){
 const out={};let g=[1,0];for(let j=0;j<r;j++)g=mul(g,[1,1]);
 for(const [w,L] of by)for(const x of L)for(const y of L)for(const z of L){
  const [a,b,c]=[x,y,z].map(v=>{const [u,t]=mul(g,v);return mod(u*u-t*t)});
  for(const sign of r===0?[1]:[1,-1]){
   const S=2**r*w, d=sign*c;
   const y=[a+b+d,a-b-d,-a+b-d,-a-b+d].map(z=>mod(S+z)/4).sort().join("");
   if(y.includes("."))throw Error("parity");
   out[y]=(out[y]||0)+1;
  }
 }
 console.log({r,out});
}
~~~
