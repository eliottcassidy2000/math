# Two marginal runs do not control the mixed apex: an exponential counterexample

The [multiplicity interval theorem](https://github.com/eliottcassidy2000/math/blob/320a8a3995df3373865f0ceb55adc78b98a8f0dd/research/gilbreath_multiplicity_of_residue_interval_folds_20261214.md) has a genuinely independent-input hypothesis at the final join. With correlated inputs, even if each boundary multiplicity has only **two jumps** on its fixed residue grid, their joint apex multiplicity can have exactly **2^(d+1)−2 jumps** after d preliminary folds. This happens with one exact common middle tape, one affine coupling of the two seed heights, and one shared modular transcript through every row. The statement is about the complexity of the exact constant-run description on the named grid, not a lower bound against all compressed representations.

## Construction

Fix an even modulus M, let K=2M and n=2^d, and take the d middle half-gaps
`g_i=K·2^(d−1−i)·3^i   (0≤i<d).`
A full input has left seed x and right seed x+S with S=K(3^d−1)/2; count one input for every x≡M/2 mod M in (K,nK). Each of the n−1 half-open blocks after the first contains exactly two such seeds. All middle drivers are multiples of M. Both boundary residues stay M/2 throughout the first d folds (minus is the same as plus on this residue), so the full diagrams have the same residue at every named site, with final apex residue zero.

Forward difference of the geometric middle tape gives left drivers K·2^(d−1−t) and right drivers K·3^(d−1−t). The right boundary strictly falls at every comparison and ends at x. The left boundary follows the complete dyadic [fixed-tail sign codebook](https://github.com/eliottcassidy2000/math/blob/46ad88fc1b9495093fd86e2fc8345f904b7dd42f/research/gilbreath_fixed_tail_complete_sign_codebook_minimum_seed_span_20261214.md), a triangle wave on these blocks. For j=1,…,n−1 and x∈(jK,(j+1)K) it is x−jK when j is odd, and (j+1)K−x when j is even. This follows from breakpoints at every multiple of K, extrema alternating 0 and K, and F(0)=K. Because x>K, the final apex is always x minus the left value.

The left marginal lies at M/2 and 3M/2, both with weight n−1; the right marginal is the entire allowed x-grid with weight one. Thus both have two jumps on their own residue grid. They are not independent. In each odd block the final apex is the single plateau jK, with multiplicity two. Each even block between two plateaus emits exactly the two points (j−1)K+M and (j+1)K−M, each with multiplicity one. Therefore on the step-M apex grid, from one plateau to the next the consecutive multiplicities are
`2,1,0,1,2.`
There are 2^(d−1) plateaus. Count four jumps between each pair and two outer jumps, giving 2^(d+1)−2. For example d=8 yields 510 jumps from two constant marginal runs.

**What fails.** The marginal run lists alone cannot be combined by Cartesian product when the seeds have a common mark. The affine coupling here is enough to force exponentially many exact jumps on the fixed residue grid, although the resulting profile itself has a short periodic description by an additional clock. No assumption about actual consecutive primes realizing all paired seeds is made, and the result does not bound wall heights.

## Replay

```js
function verify(d,M){
 const K=2*M,a=M/2,H=2**d,S=K*(3**d-1)/2,g=Array.from({length:d},(_,i)=>K*2**(d-1-i)*3**i);
 const L=new Map(),R=new Map(),F=new Map(),put=(m,v)=>m.set(v,1+(m.get(v)||0));
 for(let x=K+a;x<K*H;x+=M){
  let row=[x,...g,S+x];
  for(let j=0;j<d;j++)row=row.slice(1).map((y,i)=>Math.abs(y-row[i]));
  if(row[1]!==x||row[0]%M!==a)throw Error("boundary");put(L,row[0]);put(R,row[1]);put(F,Math.abs(row[1]-row[0]));
 }
 let jumps=0,old=0;
 for(let x=0;x<=(H+2)*K;x+=M){
  const actual=F.get(x)||0;
  const i=x/K,expected=x>=K&&x<=(H-1)*K?(i%2===1?2:x%K===M?1:0):0;
  if(actual!==expected)throw Error("profile");if(actual!==old)jumps++;old=actual;
 }
 if(L.size!==2||L.get(a)!==H-1||L.get(a+M)!==H-1||R.size!==2*(H-1)||jumps!==2*H-2)throw Error("count");
 return jumps;
}
for(let d=1;d<=8;d++)for(let M=2;M<=18;M+=2)verify(d,M);
```
