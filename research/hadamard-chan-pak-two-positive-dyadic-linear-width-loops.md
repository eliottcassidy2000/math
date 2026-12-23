# Two positive dyadic loops: a uniform linear-width Chan–Pak compiler

2026-12-23. Resolves the unrestricted-binary-word linear-width problem left open by [the signed bit-reversal frame](https://github.com/eliottcassidy2000/abstract-structures/blob/633b2a2588c72cde2378b6935676842a16cce85f/frontier/chan-pak-bit-reversed-signed-dyadic-loop-bank.md) and the quadratic positive compiler [9b7ca80](https://github.com/eliottcassidy2000/math/commit/9b7ca80d8a5d78405c0eaa37ae92fa8eb4b0c9d1). **For every k>=1, two positive reset words of length 3k+3 each suffice to set an arbitrary dyadic u register, with the same fixed high-frame multiplier for both words.** Full (p,u) pair coverage modulo 2^k is achieved at common physical width 8k+11 (and every greater width); fixed partner 110 has full odd-residue coverage at common width 7k+9. Neither assertion concerns the narrower 0/10 grammar or exact integer count realization.

The key is to enlarge the low frame by ONE bit, then average over the common high multiplier. That makes the image strictly larger than half the residue circle, and two positive loops follow by the pigeonhole principle. There is no signed subtraction or Kneser theorem in the final proof.

## 1. Marked pair statistic and high-frame projection

Let M=2^k, n=2M. Use F(p)=p-Q(2p)=-u(p), known from the one-apex tournament count. It obeys F(2p)=F(p), F(2p+1)=F(p)+ceil(p/2), and the exact concatenation law
  2F(P*2^w+x)=2F(P)+2F(x)+P R_w(x)+(P mod2) x_(w-1),
where R_w reverses exactly w bits. This is the block law of [THM-5141](https://github.com/eliottcassidy2000/math/blob/7fee91f7891dc199ac2bfd5ee90502d8dc67d5dc/01-canon/theorems/THM-5141-one-apex-counts-three-quarters-exponent-reversal-graph-energy.md). It follows directly by summing the recurrence at each one bit.

With x in [0,n), a in [0,M), define
  G_a(x)=F(x)+a R_(k+1)(x) mod M.
The physical framed address p*=a*2^(k+2)+x (one intervening zero) has
  F(p*)=F(a)+F(x)+a R_(k+1)(x).
Thus, up to the fixed translation F(a), G_a is the set of positive increments obtainable from that high-frame family. We show that at least one a has |image G_a|>M/2.

## 2. Exact averaged collision bound

Write E_a=#{(x,y) in [0,2M)^2:G_a(x)=G_a(y)}, ordered pairs. Average over all M choices of a. Diagonal pairs contribute exactly 2M.

If the slopes R_(k+1)(x),R_(k+1)(y) agree modulo M, then x,y have the same top k bits. Apart from the diagonal they are 2z and 2z+1, z in [0,M). Their F difference is ceil(z/2), nonzero modulo M unless z=0. The only off-diagonal slope-identical collisions are therefore (0,1),(1,0), contributing 2 in total to every E_a.

Otherwise let j be the number of common most significant bits of x,y, so 0<=j<k. Their slope difference has exact dyadic valuation j: the equal high bits of x,y become the equal low bits of the reversed addresses. A collision exists for a iff F(x)-F(y) is divisible by 2^j, and then exactly 2^j of the M multipliers work.

* j=0: every pair with opposite top bits has odd slope difference, hence exactly one multiplier. There are (2M)^2/2 such ordered pairs, so their averaged contribution is 2M.

* 1<=j<k: write x=P*2^w+s,y=P*2^w+t, w=k+1-j, with a shared j-bit prefix P and opposite top bits of s,t. Put D=R_w(s)-R_w(t), an odd integer. From the exact concatenation identity, if P=2z+e then
  F(x)-F(y)=F(s)-F(t)+zD+e[D+s_(w-1)-t_(w-1)]/2.
The last bracket is an integer. For each parity e in {0,1}, z runs over [0,2^(j-1)); the necessary congruence F(x)-F(y)=0 mod 2^j has at most ONE z because D is odd. Thus at most two shared prefixes P work for each ordered opposite-top-bit window pair. Their number is 2^(2w-1), so at most 2^(2w) physical pairs can contribute. Each contributes at most 2^j/M to the averaged energy. Hence the contribution at j is <=4M/2^j.

Summing these disjoint cases gives the exact bound
  (1/M) sum_a E_a <= 2M + 2 + 2M + 4M sum_(j=1)^(k-1) 2^-j = 8M-6.
This includes k=1 (the sum is empty). Some multiplier has E_a<=8M-6. Cauchy-Schwarz on the 2M input witnesses implies
  |image G_a| >= (2M)^2/E_a >= 4M^2/(8M-6) > M/2.
Let A be the translated image F(a)+image G_a. For every target t modulo M, the two subsets A and t-A both have more than M/2 elements, hence intersect. Therefore A+A=Z/M. This is a genuine positive two-return theorem; no cancellation of physically unrealizable negative words is used.

## 3. Literal physical reset and common width

A current strong binary word B=2p is zero-ended. Appending L physical bits of value 2v (where v<2^(L-1)) changes the register to p_new=2^L p+v. If p=0 mod M and v has zero top bit in its L-bit frame, the exact block law gives
  F(p_new)=F(p)+F(v) mod M,
since R_L(v) is even and the mixed term P R_L(v)/2 is divisible by M. Choose
  v=2^k*(a*2^(k+2)+x), x in [0,2M).
Then v<2^(3k+2), so pad the *physical* appended binary integer 2v to exactly L=3k+3 bits. The top bit of the L-bit representation of v is zero. Also v=0 mod M, so this positive word takes p=0 mod M back to p=0 mod M, with F increment in A (F unchanged by the k trailing zeros).

For every desired increment use the two x witnesses supplied by A+A=Z/M. Both use the same multiplier a chosen only from k, not the target. Each physical loop has identical length L. To start with a strong shore, take the fixed word 100 (p=2,F=0), append k zeros to zero p modulo M. After the two loops, append the target p0 in a padded zero-ended physical suffix of length k+2 (value 2p0), which changes F by F(p0) mod M, with no cross defect. Before the two loops select their target sum to subtract this known increment from the desired F. The total width is
  3+k+2(3k+3)+(k+2)=8k+11.
For x-only Hamilton residues omit the final suffix: p=0 and H with fixed 110 is 11+24p+10u, yielding every odd residue modulo 2^k (k=1 trivial). Width 7k+9. Padding at the initial p=0 seam preserves both modular coordinates while allowing every longer prescribed width.

The result is order-optimal in k for width (a full state bank has M^2 pairs, hence needs at least 2k independent input bits). The proof gives a deterministic search for the common multiplier by comparing energies, O(M^2) arithmetic operations, not a logarithmic-time search. Once the multiplier and representatives are tabulated, any target is a two-set intersection. No optimal constant for width or necessity of exactly two loops is claimed. The advantage over the finite 2k+3-bit return experiment is uniform proof at every dyadic depth, by adding a longer high frame and one extra low bit.

## Exact replay
Here is the independently executed energy and full two-sum check through k=12. The smallest computed image size at k=12 using a minimum-energy multiplier is 3,602 of 4,096. The guaranteed bound is strictly more than half at *all* depths. The finite numbers are illustrative, not premises.
```js
for(let k=1;k<=12;k++){
 let M=1<<k,N=2*M,F=new Int32Array(N),R=new Int32Array(N);
 for(let p=1;p<N;p++){F[p]=F[p>>1]+((p&1)?((p>>1)+1>>1):0);R[p]=(R[p>>1]>>1)|((p&1)?N>>1:0)}
 let best=Infinity,a0=-1,avg=0;
 for(let a=0;a<M;a++){let s=new Uint16Array(M),E=0;
  for(let p=0;p<N;p++){let v=(F[p]+a*R[p])&(M-1);E+=2*s[v]+1;s[v]++}
  avg+=E;if(E<best){best=E;a0=a}
 }
 if(avg>M*(8*M-6))throw Error("energy");
 let rep=new Int32Array(M).fill(-1),cnt=0;
 for(let x=0;x<N;x++){let v=(F[a0]+F[x]+a0*R[x])&(M-1);if(rep[v]<0){rep[v]=x;cnt++}}
 if(cnt<=M/2)throw Error("size");
 for(let t=0;t<M;t++){let found=false;
  for(let u=0;u<M;u++)if(rep[u]>=0&&rep[(t-u)&(M-1)]>=0){found=true;break}
  if(!found)throw Error("pair")
 }
 console.log(k,a0,cnt,best,avg/M)
}
```

## Structural synthesis and scope
- [Reversal graph 3/4 exponent](https://github.com/eliottcassidy2000/math/blob/7fee91f7891dc199ac2bfd5ee90502d8dc67d5dc/01-canon/theorems/THM-5141-one-apex-counts-three-quarters-exponent-reversal-graph-energy.md): classify collisions by the first differing physical address; the high prefix residue then controls a genuine mixed integer term. Here divisibility by a power of two eliminates the difficult gcd average.
- [Positive determinant bit-reversal correction](https://github.com/eliottcassidy2000/math/blob/20a510185bd3a59e3ba59aa81f91b7fba90bb51d/05-knowledge/results/positive_trace_exponent_binary_bit_reversal_defect_20261210.md): the separator makes the high frame enter exactly linearly.
- [November Gaussian recontact](https://github.com/eliottcassidy2000/math/blob/e079b61a0dbe776cecf9270ee8b1e1177d937e82/05-knowledge/results/chanpak_moonshine_prime_blocks_20261118/GAUSSIAN_POLARIZATION_AND_RECONTACT.md): a signed contrast does not itself give a positive count; the extra low bit supplies enough marked witnesses for the positive sumset.
- [Two-shore density theorem](https://github.com/eliottcassidy2000/math/commit/fba707f18d456a0acb1080a983e6fffb922a06f1) and [135 primitive partners obstruction](https://github.com/eliottcassidy2000/math/commit/caeefb252d6a425b7fb02dfcac9b191046ee084b): a modular construction can be optimal in width while still sparse in actual counts. This closes the dyadic modular width problem in unrestricted strong words, not Chan-Pak's unrestricted Hamilton-count realization conjecture. The odd modulus component and simultaneous linear-width CRT are separate questions.
