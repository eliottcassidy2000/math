# The prime wheel of a sign codebook can shrink from 231 to 3

The [geometric prime palette](https://github.com/eliottcassidy2000/math/blob/13e878f8be1a0e1d24378c162bc7cb8f9ac481a9/research/gilbreath_geometric_codebook_exact_primitive_root_prime_palette_20261214.md) is exact for its particular lift, but not intrinsic to the dyadic driver. Use the [atlas boundary append rule](https://github.com/eliottcassidy2000/abstract-structures/blob/add92462c27d1df9339e8e7b5a231a756aa9f797/cards/marked-ray-escape/gilbreath-programmable-driver-pascal-observability.md) with the full inverse, not just the large branch: for a requested apex b and earlier right edge c, run upward starting at b and take either nonnegative solution c_j+b or c_j−b at each step, substituting the retained value for b and keeping the final appended entry positive. The resulting possible new last entries can have very different prime-offset profiles without changing the left edge at all.

## Exact criterion independent of the lift

Let g be a positive normalized right tape of length d≥2, with left edge (2^(d−1),…,1). For scale K≥2 the right tape is Kg and the left seeds are x_t=1+Kt, 0≤t<2^d. The driver is still exactly the shifted dyadic codebook. By induction the union of strict-comparison breakpoints is precisely K,2K,…,(2^d−1)K: the first fold reflects the smaller dyadic breakpoint set about the new central breakpoint. Each branch sign word occurs on a different interval. Thus exactly these seeds realize all sign words irrespective of which tape supplies the left edge.

For an odd prime p define C_p as the set modulo p of the d+1 normalized right prefix sums, including zero. The complete pattern of prime offsets is zero followed by 2x_t+2K C_p. If p divides K, this uses at most two residues; if p>d+2, the number of named forms is too small to cover p. Otherwise multiplication by 2K is invertible and the translations 2x_t cover all residues. If |C_p|≤p−2, every translation is safe. If |C_p|=p−1, exactly one translation is bad. If |C_p|=p, every translation is bad. In the last two cases p must divide K for the *whole* sign codebook to be admissible. The exact minimal odd-prime palette is consequently the product of the p≤d+2 with |C_p|≥p−1, for any lift. Prime 2 is automatically safe. Prime 3 is unavoidable for every lift, since the first nonzero right prefix sum is 2^(d−1), a unit modulo 3.

In particular the geometric method's primitive-root primes arise from a feature of its particular prefix-sum walk, not from information in the common driver. The general partial-bank rule is also exact: a missing palette prime with |C_p|=p deletes the whole bank; absent that case, every missing palette prime deletes a single congruence class of t and CRT combines the exclusions.

## Finite optimality certificate

The search used the inverse append rule, using the subsearch in which even intermediate inverse values are positive, and retaining only tapes whose prefix sum set never reaches p−1 for odd p≥5. To find a witness repeatedly I prioritized candidates with fewer distinct residues at the small primes; no claim relies on search order or on rejecting branches not visited. The displayed exact replay below requires only direct differences and modular prefix sums, not the search.

A single tape at depth D gives all smaller depths at scale 3. Restrict to its first d gaps. They are divisible by 2^(D−d): reverse the last appended column starting at the current requested apex, inductively, since both the earlier edge and the requested apex have the requisite factor of two. After dividing by that factor the left edge is (2^(d−1),…,1). Odd-prime prefix-sum support cannot increase just by taking a prefix and rescaling by a unit.

The witness therefore attains the absolute lower bound K=3 **within this fixed dyadic-driver, equally spaced seed family** through every listed depth. This is a proof of local admissibility, not observed prime occurrences. With Dickson one can realize each of these patterns as consecutive primes using the usual larger covering primes and CRT, and choose the same prime-label vector mod 6 for every word. This gives no proof that the palette stays bounded at all depths, or that the actual prime-2 boundary selects a specified branch.

One witness of depth **30** certifies depths **2–30**. At depth nine the geometric scale falls from 231 to **3**, with all 512 sign words still locally admissible; the depth-30 certificate admits all 2^30 words in the same local sense. To make the unbounded question precise, form the tree where a normalized tape is a child of its prefix divided by two. The inverse fold gives finitely many children, and admissibility at scale 3 is inherited along edges. Arbitrarily large finite heights would therefore give one infinite coherent branch by König's lemma. The certificate gives a single branch segment, not that infinite branch.

~~~js
const T=[536870912,805306368,671088640,872415232,637534208,285212672,713031680,985661440,606076928,961544192,1239941120,903610368,679084032,316866560,748781568,246005760,622272512,367759360,196589568,64578560,95613440,11464960,7818112,26266048,1124640,63533200,15609720,1103620,1647090,4289197];
const prime=p=>{if(p<2)return false;for(let j=2;j*j<=p;j++)if(!(p%j))return false;return true;};
for(let d=2;d<=T.length;d++){
 const g=T.slice(0,d).map(x=>x/2**(T.length-d));
 if(g.some(x=>!Number.isSafeInteger(x)||x<=0))throw Error("prefix scale "+d);
 let u=g.slice();for(let j=0;j<d;j++){if(u[0]!==2**(d-1-j))throw Error("left driver "+[d,j]);u=u.slice(1).map((x,i)=>Math.abs(x-u[i]));}
 for(let p=5;p<=d+2;p++)if(prime(p)){
  const s=new Set([0]);let v=0;for(const x of g){v=(v+x)%p;s.add(v);}
  if(s.size>p-2)throw Error("suffix palette "+[d,p]);
 }
}
~~~

## Corollary: sharp odd-seed ceiling under full admissibility

Combine the witness with the [ternary lower bound for odd seeds](https://github.com/eliottcassidy2000/math/blob/f2cdc66e499fc91e46b0cadd805fc95a370b9924/research/gilbreath_prime_codebook_mod_two_sharp_ternary_seed_ceiling_20261214.md). In the t-th chamber select the first odd seed strictly above 3t, namely 3t+1 for even t and 3t+2 for odd t. Its ceiling is 3·2^d−1 and the previous prefix-sum test protects every translation, not just the original equally spaced seeds. Thus the known ternary lower bound is the exact ceiling even for fully admissible patterns in depths 2–30, without a geometric-tail restriction. The common modular label vector can now be imposed mod 4, since every seed is odd and the right tape is fixed. Actual prime realization is still conditional.
