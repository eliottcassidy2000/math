# Height-five wall origins: a four-prime character gate for the remaining bridge

A necessary test on actual prime labels, checked through 19,999,999; **no asymptotic exclusion**. Start with the [forced gcd tolls](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md), [fixed-anchor mod-3 fences](https://github.com/eliottcassidy2000/math/blob/a478293dbbd1c48ce5a2eded15a15adc7e6cdd8e/research/gilbreath_small_origins_mod_three_and_last_charge_blackout_20261214.md), and [exact integer strip tests](https://github.com/eliottcassidy2000/math/blob/83b78b288ba5f492ceb19b14f71be3c4f42dc48f/research/gilbreath_rule90_constant_wall_runs_exact_strips_20261214.md). The new gate needs no row-two integer heights, absolute-difference signs, or assumed path turns. It uses the mod-3 character on four primes and the mod-4 prime labels for Rule 90. Together those are exactly the two labels in the reduced mod-12 alphabet (for primes above 3).

Let p_0=3 and g_i=(p_(i+1)−p_i)/2. Write w_t=D^t(g)_0 mod 2. The inherited height-five reduction says any such origin reaching wall at depth t has height 2 on arrival. Its first two charges are 1 each, leaving height 3 at depth 2. At the last odd wall bit d<t it must pay its final 1, and every intermediary step between depth 2 and depth d has zero charge. The full support of its depth-d cell in row two has length d−1. That cell starts at some i∈[0,t−d], because it is inside the final cone. Every row-two value on that support is divisible by 3: reconstruct the support modulo 3 backwards from constant height 3 and zero siblings, or use the row-gcd identity. Thus any certain nonmultiple anywhere in that interval vetoes that choice of i.

## Which four labels give an order-free nonmultiple?

Use x_j∈{0,1} for the two reduced residues of p_(i+j) mod 3, j=0,1,2,3; require i≥1. After an invertible scalar multiplication, the three half-gap residues are the consecutive differences a,b,c of the x's. If D²(g)_i is zero mod 3 then (b−a)²=(c−b)² mod 3, regardless of the signs of the first differences. Equivalently a=c or a+c=2b mod 3. Directly testing the sixteen possible x-words, the necessary equality fails exactly at
```
0001   1000   1110   0111
```
That is a triple repeat abutting a switch. Hence any putative bridge interval must have a prime mod-3 label word that is constant or has *no* equal triple: a triple in a nonconstant word has an adjacent switch on at least one side and triggers the gate. Conversely, avoiding these four patterns says only that the gate does not veto the word, not that D² is divisible by 3 on it.

Let L(i) be the distance from i to the first veto index at or after i (or infinity), counting the untested prime 3 as a non-veto. Put B(r)=max_{0≤i≤r} L(i). At white depth t after latest odd depth d≥2, if B(t−d)<d−1 then the height-five origin is impossible, even allowing arbitrarily many turns. This checks all candidate windows, not just the intersection of their supports. Each L is computed by one backward pass over the labels, and B by a prefix maximum. The wall parity w is computed by a binary subset-XOR transform in O(N log N), O(N) storage; the two screens after that are linear. When truncating to N gaps, treat the untested far end as veto-free through its last observable row-two entry. For any tested apex, every support lies wholly before that end. This makes its finite clipping harmless.

## Consecutive-prime replay

There are 1,270,605 half-gaps, 271,609 four-label vetoes, and 635,664 white depths in the sample. The gate plus impossible early charge timing leaves just six cells, at depths 8–13 (final primes 31–53). The exact wall through 53 is (1,0,1,1,1,1,1,1,0,0,0,0,0,0), so the six are harmless. The longest observed white run is 21. This does not settle the relative sizes of B(t−d) and d on the infinite anchored prime sequence, nor does it screen origins larger than five.

```js

function audit(N){
 const c=new Uint8Array(N+1), p=[];
 for(let q=2;q<=N;q++)if(!c[q]){if(q>2)p.push(q);for(let m=q*q;m<=N;m+=q)c[m]=1;}
 const n=p.length-1, w=new Uint8Array(n);
 for(let i=0;i<n;i++)w[i]=((p[i+1]-p[i])/2)&1;
 for(let b=1;b<n;b*=2)for(let i=0;i<n;i++)if(i&b)w[i]^=w[i^b];
 const cap = new Int32Array(n); let next=n-2, barriers=0;
 for(let i=n-3;i>=1;i--){
  const [a,b,c,d]=[p[i]%3,p[i+1]%3,p[i+2]%3,p[i+3]%3];
  if(b===c&&((a===b)!==(d===b))){next=i;barriers++;}
  cap[i]=next-i;
 }
 cap[0]=cap[1]+1;
 for(let i=1;i<n;i++)cap[i]=Math.max(cap[i-1],cap[i]);
 let d=-1,zeros=0,excluded=0, undecided=[],longest=0,excludedAtPositiveStart=0,wherePrefixOverlaps=0;
 for(let t=0;t<n;t++){if(w[t]){d=t;continue;}
  const r=t-d;longest=Math.max(longest,r);zeros++;
  if(d<2||cap[r]<d-1){excluded++;if(r>0&&d>=2)excludedAtPositiveStart++;}else undecided.push([t,p[t+1],d,r,cap[r]]);
  if(r>=d-1)wherePrefixOverlaps++;
 }
 return {N,n,last:p.at(-1),barriers,zeros,excluded,undecided,longest,excludedAtPositiveStart,wherePrefixOverlaps};
}

console.log(audit(20000000));
```
