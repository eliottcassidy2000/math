# Opposite prime runs force odd cells on each strided rail

The [opposite-block support bound](https://github.com/eliottcassidy2000/math/commit/133600bf091f7c61c2feecd19ebd5704d7ecdb50) counts all odd cells together. The [short-interval full-rank theorem](https://github.com/eliottcassidy2000/math/commit/f1f60dff172e5a732a5bc7b8686a7959fe6a235d) detects each nonzero filter somewhere in a local box. A stride gives a stricter intermediate invariant: every one of its position residues must separately carry a Pascal lower bound, not merely one live position among all of them.

Put b_i=(p_i−1)/2 mod 2 on the odd primes and let E be the forward prime-index shift. For stride s≥1 and order k≥1 consider G=(1+E^s)^k. Suppose a corridor contains sk consecutive zero bits and sk consecutive one bits, in either order. On **each** class of starting indices modulo s it contains at least
```
 2^popcount(k−1)
```
fully supported odd outputs of G. A single step between the two blocks attains this bound on every rail. When s is a power of two, G=(1+E)^(sk), so this is a statement about **actual Gilbreath half-gap row sk−1**, whose parity is (1+E)^(sk)b. When s is odd and greater than one it is a strided observer, not that ordinary row.

**Proof.** Restrict the corridor to one index residue modulo s. It has at least k bits of each constant block, so the forward read on that residue is just the kth binary difference of this subsequence. Extend at each end by its adjacent constant; any nonzero read of the extended subsequence is already fully supported inside the original corridor, because a crossing window sees only the matching k-block. On subtracting the left constant, let its binary series be U(z). Its first difference A=(1+z)U is a finite polynomial with A(1)=1, by telescoping across the opposite constants. The kth difference is (1+z)^(k−1)A, up to address convention. The [exact-multiplicity Pascal weight lemma](https://github.com/eliottcassidy2000/math/commit/133600bf091f7c61c2feecd19ebd5704d7ecdb50) bounds its weight by 2^popcount(k−1). A step has A a monomial, so its kth difference is a shifted Pascal row. Apply independently to all s residues. More precisely, in the address j internal to any one rail (using the backward-difference output address), the defect bits e_j satisfy sum_j binom(j,h)e_j=0 modulo two for h<k−1, and the same sum is 1 for h=k−1. These are the coefficients of (1+z)^h in the expansion at z=1, so this is an exact phasewise checksum, not only a lower bound: at k=1 it is the [per-phase count parity law](https://github.com/eliottcassidy2000/math/commit/2e0aea3070e587d074b73379bd5a2595f2a20ba7). For k>1 the total in each phase is even, but the higher checksum witnesses that the phase cannot vanish.

For s a power of two this recovers the earlier **total** 2^popcount(sk−1), since sk−1=s(k−1)+(s−1) has disjoint sets of digits in the two summands. The new conclusion is its partition into s separate lower bounds. In particular at row d=2^a−1 take k=1 and s=2^a: each of the s shifted ending strips contributes at least one mismatch, rather than all s mismatches being allowed to sit in one strip. No distributional independence is asserted.

**Short boxes on the actual primes.** Fix s,k and eta>0 with 7/12+eta<1. The [Maynard short-interval theorem](https://arxiv.org/pdf/1405.2593#page=3) with the explicit [CRT isolation packet in the archive](https://github.com/eliottcassidy2000/math/blob/f1f60dff172e5a732a5bc7b8686a7959fe6a235d/research/fermat_gilbreath_short_interval_odd_cells_and_filter_rank_20261214.md) provides a run of each mod-4 ending of any fixed length, in every sufficiently large [Y,Y+Y^(7/12+eta)]. Choose length sk. Each such box contains the stated per-residue witnesses. Disjoint boxes below X then give at least a constant times 2^popcount(k−1) X^(5/12−eta) actual odd output cells **in each fixed residue class of global prime index modulo s**. The implicit constants and onset may depend on s,k,eta. The multiplicity proof also transfers to the disjoint multiplicative boxes of the [growing-depth opposite-block argument](https://github.com/eliottcassidy2000/math/commit/133600bf091f7c61c2feecd19ebd5704d7ecdb50), giving a constant times 2^popcount(k−1) log X per phase uniformly when sk is at most a sufficiently small constant times log log X. Neither estimate locates an odd cell at the apex or implies it is orange; its integer value may be one.

## Exact consecutive-prime replay

The sieve through two million checks 4,483 corridor/observer pairs for the four (s,k) below. For (2,2) the corridor 6829 through 6907 has exactly two odd ordinary row-three cells on each phase. For (3,2), the corridor 147949 through 148151 has exactly two odd strided outputs per phase. The same corridor gives equality on each of two phases in ordinary row five, using (2,3).
```js
const N=2_000_000,com=new Uint8Array(N+1),p=[];
for(let j=2;j*j<=N;j++)if(!com[j])for(let k=j*j;k<=N;k+=j)com[k]=1;
for(let j=3;j<=N;j+=2)if(!com[j])p.push(j);
const b=p.map(x=>(x>>1)&1),runs=[];
for(let i=0;i<b.length;){let j=i+1;while(b[j]===b[i])j++;runs.push([i,j]);i=j;}
const pop=x=>x.toString(2).replace(/0/g,"").length;
for(const [d,k] of [[2,2],[3,2],[2,3],[3,3]]){
 const w=d*k, target=2**pop(k-1);let hit=null,checks=0,prev=null;
 for(const [a,e] of runs)if(e-a>=w){
  if(prev!==null&&b[prev[0]]!==b[a]){
   const l=prev[1]-w,h=a+w,v=Array(d).fill(0);
   for(let i=l;i+w<h;i++){let o=0;for(let j=0;j<=k;j++)if((j&k)===j)o^=b[i+d*j];v[i%d]+=o;}
   if(v.some(x=>x<target))throw Error([d,k,l,h,v]);
   checks++;if(hit===null&&v.every(x=>x===target))hit={endpoints:[p[l],p[h-1]],length:h-l,counts:v};
  }
  prev=[a,e];
 }
 console.log({d,k,checks,hit});
}
```
