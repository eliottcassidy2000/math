# A three-lane inverse for nonzero mod-three runs

The [single-cell mod-three sign test](https://github.com/eliottcassidy2000/math/blob/38797f236130c9c93ef700d256b1644a2532dea2/research/gilbreath_prime_mod3_depth_two_exact_joint_sign_bit.md) reads two adjacent first-fold signs. For an entire run of second-fold multiples of 3, those local tests glue into an exact three-lane inverse. The local sign bits cannot be chosen independently on a long nonzero run.

Let p_0,…,p_(m+1) be odd integers whose residues avoid 0 mod 3 (in the prime application, consecutive primes above 3). Put h_i=(p_(i+1)−p_i)/2, d_i=h_(i+1)−h_i, and σ_i=sign(d_i). A run of m−1 second-fold multiples of 3 fixes all m residues |d_i| to the same κ. If κ=0, the entire prime-residue packet is monochromatic. Take instead κ in {+1,−1}.

Write r_i=+1 for residue 1 and −1 for residue 2, and x_i=(1+r_i)/2. No triple can be monochromatic, and d_i modulo 3 is minus the majority letter of (r_i,r_(i+1),r_(i+2)): all three coefficients of 2d_i are 1 mod 3. Thus the named signs determine the integer triple counts
```
c_i = x_i+x_(i+1)+x_(i+2) = (3−κ σ_i)/2  in {1,2}.
x_(i+3)−x_i = c_(i+1)−c_i.
```
For each lane i mod 3 integrate the displayed steps, starting at zero. If its prefix sums have range greater than 1, the sign word is impossible. Otherwise a range-one lane has one possible starting bit, and a range-zero lane has two. Keep just the choices whose first three bits sum to c_0. This is necessary and sufficient at the residue level, without testing all prime words. Each feasible sign word has at most three prime-residue preimages for prescribed κ (at most six without κ).

## Exact language size

Let t_j be the number of indices i=0,…,m−2 congruent to j mod 3 and use F_1=F_2=1. For either fixed nonzero κ, the number of possible length-m strict sign words is
```
2 F_(m+3) + 2 − 2 Σ_(j=0)^2 2^(t_j).
```
There are 2F_(m+3) source words of length m+2 avoiding constant triples: their runs have length 1 or 2, and the colors alternate. If two sources yield the same c, their difference is stride-three periodic and has first-three sum zero. Any nonzero difference therefore has lane pattern (1,−1,0) up to permutation, with the first two involved lanes necessarily constant in the sources. Conversely the two constant lanes can be swapped when the remaining lane changes and the two constant bits sum to one. Thus each constant c word has three preimages; each nonconstant c word whose changes use exactly one lane has two; all other feasible words have one. Every selection of at least one change in one lane occurs, by varying that lane and keeping the others oppositely constant. Count two starting colors and subtract the two-fold excess at the two constant words and the one-fold excess at 2 Σ_j(2^(t_j)−1) varying words. The first eight values are 2,4,8,16,28,50,88,148, checked through m=17 by enumerating binary sources. The permitted fraction of strict sign words decays like (φ/2)^m. This is counting, not a probability law for actual prime signs.

The residue-level language is also exact for **admissible increasing odd integer packets**, without assuming these are primes. Given a feasible source x, choose the half-gap residues forced by it. The comparisons σ_i orient the path of half-gaps acyclically, so choose integer ranks increasing along every demanded comparison and set each positive half-gap to three times its rank plus its chosen residue (shift ranks if needed). To arrange admissibility, dilate all differences by a positive integer congruent to 1 mod 3 and divisible by every other prime ≤m+2. Choose a translation congruent to the desired p_0 mod 3 and a unit mod every such prime, including 2. The residues, signs and divisibility remain unchanged. Larger primes cannot be covered by m+2 positions. This does not produce consecutive actual primes.

## Actual runs through 50 million

A sieve over fully supported windows gives longest second-fold divisible runs of lengths **12,19,12** for common first-fold residues κ=0,1,2, respectively. The length-19 packet begins at 3813773 and ends at 3814127, with residue word
```
2112121212211221121212
```
and signed first-fold word
```
---+-+-+++--++---+-+
```
There are 20 consecutive first-fold entries of residue 1 there. Thus the longest row-two run in this finite prefix does not come from a monochromatic string.

```js
const N=50000000,S=new Uint8Array((N>>1)+1),P=[];
for(let i=3;i*i<=N;i+=2)if(!S[i>>1])
  for(let j=i*i;j<=N;j+=2*i)S[j>>1]=1;
for(let i=5;i<=N;i+=2)if(!S[i>>1])P.push(i);
const Max=[0,0,0],first=[0,0,0];let prev=-1,l=0;
for(let i=0;i+2<P.length;i++){
  const d=(P[i]+P[i+2]-2*P[i+1])/2,k=Math.abs(d)%3;
  l=k===prev?l+1:1;prev=k;
  if(l>Max[k]){Max[k]=l;first[k]=P[i-l+1];}
}
if(Max.join()!=="13,20,13"||first.join()!=="19725473,3813773,13487267")
  throw Error({Max,first});
```

The three-lane inverse provides an arithmetic observer for the next persistence test. It does not bound the frequency with which actual prime signs enter this smaller language at growing lengths.

## A sign-conditioned independence null on the same prime prefix

Freeze every actual sign window, including which windows have a tie. On strict windows, either draw independent fair residue letters, or draw a stationary two-state residue Markov chain fitted to the entire raw prime residue tape. Draw independently of the given sign window, but **do not** randomize the signs themselves. The exact three-lane inverse prices each accepted residue word, for either common nonzero residue κ. The expected window count is the sum of those probabilities; overlapping windows are allowed and no independence of their indicators is assumed.

```
m    strict windows   observed nonzero runs    fair null   Markov-residue null
 4        2663902                    180090  103486.719          137561.870
 8        2366067                      6275    1687.102            3118.663
12        2101245                       229      27.714              71.119
16        1866122                         8       0.455               1.620
20        1656896                         1       0.007               0.036
```

Here an occurrence is an m-cell constant **nonzero** first-fold window, not a maximal clump; it gives an (m−1)-cell second-fold divisible window. At m=12 the actual count is about 8.3 times the fair null and 3.2 times the Markov-residue null. This is finite evidence against decoupling the residues from the signs even after retaining the observed sign patterns and the observed residue transition table. These are expected counts under the specific nulls, not tail p-values, and the length-20 comparison is just one event.

To reproduce the table after making P in the sieve above, collect transition counts for x=[p≡1 mod 3] in the order 00,01,10,11. They are (655523,845128,845128,655352). Set T by normalizing each row and π_1=T_01/(T_01+T_10). For a binary sign code b of length m, enumerate nonmonochromatic (m+2)-letter words grouped by the code with positive sign when c_i=1. Accumulate their ordinary count C_b and their weight W_b=Σ π_(x0)∏T_(xi,x(i+1)). Positive κ=1 uses b; negative κ=−1 uses the bitwise complement. Thus on each strict sign window add 2C_b/2^(m+2) and W_b+W_complement(b) respectively. An integer fold run is counted whenever the nonzero-residue run ending at that index has length ≥m.
