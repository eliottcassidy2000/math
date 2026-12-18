# The second Smith tier is delayed from precision two to precision p+2

This extends [Hadamard's mixed-characteristic radix and first overlap](./absolute-shtuka-mixed-characteristic-frobenius-sharp-multidigit-radix.md). The polynomial's first change in coefficient support is not the next change in the length of the overlap. The calculation below gives the second Smith tier for all p and all rungs, and the full list at q=p².

Put R=Z_p, p prime, q=p^a, d=q/p, and consider R[X]/(X^q,(1+X)^q−1) as an R-module. A free summand is recorded as exponent infinity. When a=1 the complete list is exponent 1 repeated q−1 times, then infinity. When a≥2 put l=d/p. Then the list starts with

    1          q−d times
    p+2        d−l times
    > p+2      l times (including exactly one infinity).

In particular the first d long slots all survive untouched through precision p+2, and at precision p+3 exactly d−l of those slots stop growing. For q=9 the full list is six 1s, two 5s and one infinity. For q=p², l=1, so there is no further finite exponent.

## Proof

In the quotient by X^q set f=((1+X)^q−1−X^q)/p. Reducing the multiplication matrix from pf to f subtracts 1 from every finite exponent. The elementary valuation v_p(binomial(q,j))=a−v_p(j) gives initial mod-p order d for f. In R[[X]] write f=unit⋅g with g=X^d+pH, deg H<d. For completeness, this factorization can be made digit by digit. Start with the mod-p factor X^d times a unit. At each new digit divide the discrepancy by the existing unit modulo p, split it into the remainder of degree <d and the multiple of X^d, and use these to correct g and the unit. Completeness then gives the factors. For a≥2, the terms of f/p below degree d (here just the low-degree part of f divided by p) reduce to a polynomial of first nonzero degree l. In the factorization this low-degree reduction is H times the unit reduced mod p, truncated below d; hence H mod p has first nonzero degree l. Also f(0)=0 forces g(0)=0.

The cokernel of multiplication by f on R[[X]]/(X^q) is the cokernel of multiplication by X^q on A=R[[X]]/(g), a free R-module with basis 1,...,X^(d−1). These two presentations give the same nonunit Smith slots. In A, X^q=(-p)^p H^p. The reduction of H^p vanishes in A/p, since its first degree is pl=d. It remains to find the mod-p order after division by p, which is legal because A is free.

Write H=Σ h_j X^j. In H^p, the mixed terms are multiples of p. After division by p, their mod-p terms have degree at least pl=d because any coefficient h_j with j<l vanishes mod p. They therefore vanish in A/p. For unmixed terms with j<l, h_j^p/p is still divisible by p; those vanish too. For j≥l, reduce X^(pj)=−p H X^(pj−d). The j=l term in H^p/p is then −h_l^p H, of exact order l; all later terms have larger order. This proves that multiplication by X^q/p^(p+1) on A has rank d−l modulo p, since its reduction generates exactly the ideal (X^l) of F_p[X]/X^d. The d−l finite slots in question have order p+1 for f, p+2 for pf. Every other finite nonunit slot has higher order. Over Q_p the original f mod X^q is X times a unit, so exactly one slot is infinite. If a=1, the same factorization gives g=X and the switch to A yields only that free slot.

The first tier is therefore a radix effect and the second a second multiplication effect: replacing X^d with −pH prices the next change, and its leading p-term still vanishes because pl=d. Counting raw coefficients at their first appearance would miss that delay. The statement concerns a named two-chart integral model; it does not infer a global height inequality.
