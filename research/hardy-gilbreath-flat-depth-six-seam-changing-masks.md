# Complete flat sixth-row seam census with changing masks

Allow both phase masks and the common height offset to change across the seam. Each block has height difference Δ>0 and an eight-bit mask with odd weight on each parity class. Write the gaps as U+Δ A_i and U+s+Δ B_i. The sixth row is identically Δ across both blocks if and only if the following finite test passes:

1. k=s/Δ is an integer with |k|≤7.
2. B is A when k is even and its bitwise complement when k is odd.
3. The six crossing windows at integral height difference one pass the explicit replay below.

For |k|=0,1,2,3,4,5,6,7 the exact counts of admissible ordered masks **for each signed value** are respectively 64,64,62,52,33,15,5,1. At +7 the unique left mask is decimal 129 (bits 0 and 7), and at −7 it is decimal 126. In particular for |s|<Δ there is no nontrivial flat seam, even with permission to change the mask. At |s|=Δ every complementary mask works. The size-seven extreme is a synthetic two-block word, not a prime run.

## Quantization proof

Normalize U=0 and Δ=1; sixth differences rescale by Δ. The window starting at phase 2 contains six fixed bits followed by a single moving endpoint. At every stage that endpoint is replaced by the absolute value of its difference from an integer (in fact from 0 or 1 after the first stage). Its contribution on any interval of linearity has slope +1 or −1 in k and integer intercept: the operation preserves these facts. Therefore a value exactly 1 forces k to be an integer, with no small-drift hypothesis. Also its first-stage magnitude is at least |k|−1, and the five following comparisons reduce it by at most one each, so |k|≤7.

For integral k, take all gaps modulo 2 after the normalization; the right mask becomes B xor (k mod 2). The depth-six parity in every window is XOR at offsets 0,2,4,6. Let the parity tape be p_j. Applying this four-term identity at j and j+2 gives p_j=p_(j+8) for j=0,…,7. This proves the unchanged/complement rule. Only the 64 legal left masks and 15 integers remain. For k=0 or ±1 the condition also suffices without a replay: the first differences have magnitude at most two and no later differences increase that maximum, while all sixth values have odd parity. For larger integer k the following finite integer replay completes the classification.
```python
def read(x):
    while len(x)>1:
        x=[abs(b-a) for a,b in zip(x,x[1:])]
    return x[0]
def mask(m):
    return [(m>>i)&1 for i in range(8)]
M=[m for m in range(256) if all(sum(mask(m)[r::2])%2 for r in (0,1))]
out={}
for k in range(-7,8):
    keep=[]
    for m in M:
        x=mask(m)+[u+k for u in mask(m^(255 if k%2 else 0))]
        if all(read(x[i:i+7])==1 for i in range(2,8)): keep.append(m)
    out[k]=keep
assert [len(out[k]) for k in range(8)]==[64,64,62,52,33,15,5,1]
assert [len(out[-k]) for k in range(8)]==[64,64,62,52,33,15,5,1]
assert out[7]==[129] and out[-7]==[126]
```
With a fixed mask the nonzero flat drift can only be an even multiple; changing the mask supplies the odd multiples, not a continuous family. This extends the [fixed-mask real seam reading](https://github.com/eliottcassidy2000/math/blob/506fb0055db8c88c04ecdccce3f3ac778682e942/research/hardy-gilbreath-common-height-seam-exact-depth-six-dip.md) without a sign or small-drift cap. It keeps flat saturation distinct from modular wheel agreement and from the genuine Gilbreath leading-wall problem.
