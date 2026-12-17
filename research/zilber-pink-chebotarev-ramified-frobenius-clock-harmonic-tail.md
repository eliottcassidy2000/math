# Abelian Chebotarev: the ramified error is a marked Frobenius clock, with an exact harmonic tail

## Source ledger

The [#1150 Zilber–Pink guide](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/3d6d7dab229783e17cf83b4ad54569d226e34529/Guides/ZilberPinkHeights.md) follows its abelian Chebotarev dependency. The coded original [M67782, lines 31–56](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M67782.lean#L31-L56) already proves the exact local character read: the weighted coefficient is the order of G/I if the marked class agrees with the Frobenius power modulo inertia and zero otherwise. The following lemma, `w590750`, uses only its upper bound g/2 at ramified primes. [M17456, `w530501`, lines 130–211](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M17456.lean#L130-L211) then discards the individual marks to get the coarse weighted total 2 log|d_L| log x. [M20001](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M20001.lean) passes this through the explicit Chebotarev assembly. This note keeps the source coefficient and changes only how its positive contribution is summed.

## Exact placewise total

Let G be the abelian group of order g; at a ramified prime v write q=Nv, e=|I_v| and f for the residue degree. The Frobenius coset F_v∈G/I_v has order f: it generates D_v/I_v, where D_v is the decomposition group. Multiplication by the marked σ gives exactly the orthogonality condition already retained in M67782.

If the image of σ is outside ⟨F_v⟩, this prime has **zero excess**, even though it is ramified. Otherwise let r∈{1,...,f} be the unique positive representative with F_v^r=σ mod I_v. For H=floor(log_q x), the exact contribution to the normalized weighted excess is

    R_{v,σ}(x) = (g/e) log(q) · max(0,1+floor((H−r)/f)).

Here normalized means the source compares C_σ with g times the unramified prime-power weight, not that the total is divided by g. Each eligible exponent gives a separate term at q^k; prime ideals with the same norm remain distinct. In particular the weighted contribution's logarithmic slope is g/(ef) when the class is compatible. This is the number of primes above v. If a symmetric analytic error bound E is available before the subtraction, the sharper asymmetric interval after subtraction is [−E−ΣR_{v,σ}, E], not [−E−ΣR_{v,σ}, E+ΣR_{v,σ}].

## The unweighted correction needs no discriminant envelope

The same step function may be carried through partial summation **before** inserting any absolute bound. Each atom at q^k loses exactly the factor log(q^k), so the correction for the unweighted count at this prime is

    U_{v,σ}(x) = (g/e) Σ_{1≤k≤H, k≡r (mod f)} 1/k

for a compatible class, and zero otherwise. Equivalently R(x)/log x + ∫₂ˣ R(t)/(t log²t)dt equals U(x), including an atom at q^k=2. For fixed marked local data and x→∞, U is (g/(ef)) log log x + O(1); the finite arithmetic-progression sum is preferable in an explicit bound. Corrections for unramified proper prime powers and the original analytic estimate remain separate. If using the normalized Frobenius density 1/g at the end, divide all the correction terms by g as in the source.

For example in a quadratic extension a ramified prime has e=2, f=1; either mark gets exactly the same harmonic sum. When e=2 and f=3 in an abelian extension, the compatible marks divide the exponents into three cyclic classes; incompatible marks see none. Summing over all g marks recovers g times the full harmonic sum, since at each exponent exactly e marks lie over the indicated coset. This is a useful check against treating a pointwise g/2 maximum as if it were attained by every mark or exponent.

This is a refinement of an existing intermediate bound. It does not remove the source's analytic inputs, independently verify an effective Zilber–Pink theorem, or construct geometric descent.
