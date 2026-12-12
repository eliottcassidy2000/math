# The sharp leading cost of all pairs with a fixed even number of new ports

[The exact four-port old-pair optimum](https://github.com/eliottcassidy2000/math/commit/6b72df114ad8335aee59de1c3f8c5321a7016392) leaves the costs of pairs touching new vertices open. At the leading order in the size of the core, these contributions can be optimized completely for every fixed positive even t.

Let S be any doubly regular n-port skew-sign tournament. Among all regular extensions preserving S and adding t ports, let E_min denote the minimum of the full squared triangle-pair defect, summed over old–old, old–new, and new–new pairs. As n grows along possible orders of S, uniformly in its isomorphism type,
    E_min = [t(3t−1)/(32(t−1))] n² + O_t(n^(3/2)).
At t=4 this is (11/24)n²+O(n^(3/2)); the old-pair leading optimum alone is only n²/6. At t=2 the leading term recovers 5n²/16, agreeing with the [exact two-port formula](https://github.com/eliottcassidy2000/abstract-structures/commit/8d6f4665ab2d5d869cee37388a498bf701fbc58f).

## Why the same Gram controls all three regions

Write the ambient skew matrix as [[S,C],[-C^T,D]] and N=n+t. Old and new regularity say C1=0 and D1=C^T1. Put H=C^TC and r=C^T1=D1. Since t is fixed, D and r are uniformly bounded independently of n. The residual Q=S_ambient²+NI−J satisfies ||Q||²=32E, and
    Q_old=tI−CC^T,
    Q_cross=SC+CD−J_(n,t),
    Q_new=nI−H+ (D²+tI−J_t).
Consequently:
- ||Q_old||² = ||H||²−nt², by expanding and using tr H=nt.
- ||SC||²=tr(C^T(nI−J)C)=t n²−||r||² because the old core is doubly regular. The remainder CD−J_(n,t) has Frobenius norm O_t(sqrt n). Therefore ||Q_cross||²=t n²+O_t(n^(3/2)).
- ||nI−H||²=||H||²−t n², again by tr H=nt. The correction D²+tI−J_t has constant size, so ||Q_new||²=||H||²−t n²+O_t(n).

The cross block counts twice in the full squared norm. Adding gives the uniform formula
    32E=2||H||²+t n²+O_t(n^(3/2)).
Since H1=0, its rank is at most t−1 and its trace is nt. Cauchy–Schwarz implies ||H||²≥(nt)²/(t−1). This proves the leading lower bound including new contacts.

## Balanced sign construction pays exactly that leading cost

Take one balanced sign row v with t/2 plus and t/2 minus entries. Use it once. All other old rows are supplied in opposite pairs w,−w, spread as evenly as possible across the finitely many balanced sign-row types modulo sign. This gives C^T1=v, so we can choose D to be any near-regular t-port tournament with its high and low labels matching v. Such a board exists by deleting one vertex from the regular cyclic tournament of order t+1. This is an actual regular extension of the given S, not just a relaxation of its Gram.

The covariance of the uniform balanced sign rows has diagonal one and off-diagonal −1/(t−1). Thus
    H = [nt/(t−1)](I−J_t/t)+O_t(1),
with the error from rounding a finite number of type populations and the one unpaired row. Its squared norm is (nt)²/(t−1)+O_t(n). Substitution attains the leading lower bound. The next error scale can depend on the skew matrix of the old core and on the signs of the fans; no exact integer optimum for the full defect at finite n is asserted.
