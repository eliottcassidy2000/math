"""Cross-check the pair recurrence against the signed constant term of Long."""
from collections import Counter
from functools import lru_cache
from itertools import permutations

from check_three import constant_term, factors, schubert
from two import all_two, check, decode, expansion, flags


def signed(rho, lam, f):
    """Long (2) while retaining only terms able to reach each last power."""
    @lru_cache(None)
    def eliminate(w, target):
        j = len(target)-1
        if j < 0:
            return {0: 1}
        z = target[j]
        d = sum(x < w[j] for x in w[j+1:])
        # Long Lemma 4. At equality no transfers out of this column survive.
        if d < z:
            return {}
        if d == z:
            return eliminate(w[:j]+tuple(sorted(w[j:])), target[:j])
        result = Counter()
        if d:
            # Last descent transition, with the factor y_j absorbed into z.
            s = max(i for i, x in enumerate(w) if x < w[j])
            v = list(w)
            v[j], v[s] = v[s], v[j]
            result.update(eliminate(tuple(v), target[:j]+(z-1,)))
            for i in range(j):
                if v[i] < v[j] and not any(v[i] < x < v[j] for x in v[i+1:j]):
                    a = v.copy()
                    a[i], a[j] = a[j], a[i]
                    result.update(eliminate(tuple(a), target))
        else:
            # The remaining polynomial is independent of variable j.
            for delta, degree, sign in factors(j, lam[j+1], -z):
                goal = tuple(x-y for x,y in zip(target, delta))
                for b,c in eliminate(w, goal).items():
                    result[b+degree] += sign*c
        return {i:x for i,x in result.items() if x}
    answer = eliminate(rho, tuple(f))
    eliminate.cache_clear()
    return answer


def cross_check(n):
    tested = Counter()
    for H in all_two(n):
        if n == 10 and H not in (
                (4, 4, 6, 7, 7, 7, 7, 7, 7, 9, 9),
                (4, 4, 6, 7, 7, 7, 7, 7, 7, 8, 9),
                (3, 5, 6, 6, 6, 6, 6, 8, 9)):
            continue
        lam, p = flags(H)
        f = tuple(t-j for j, t in enumerate(p, 1))
        N = n+lam[-1]
        C = decode([n-j+l for j, l in enumerate(lam, 1)], N)
        found = {tuple(sig[i-1] for i in C): {d: c} for sig, d, c in expansion(n, H)}
        if n <= 5:
            # Exhaust all length-eligible rho, including the zeros.
            forbidden = [(i,j) for i in range(N) for j in range(i+1,N) if C[i] < C[j]]
            def candidates():
                for rho in permutations(range(1, N+1)):
                    if any(rho[i] > rho[j] for i,j in forbidden):
                        continue
                    if sum(x > y for i,x in enumerate(rho) for y in rho[i+1:]) == sum(f):
                        yield rho
            test = list(candidates())
            check(set(found).issubset(test))
        elif n == 6:
            test = list(found)
        else:
            test = [rho for rho, coeff in found.items() if max(coeff.values()) >= (3 if n == 10 else 2)]
        for rho in test:
            actual = signed(rho, (0,)+lam, f)
            if n <= 6:
                check(actual == constant_term(rho, (0,)+lam, f))
            check(found.get(rho, {}) == actual)
            tested["nonzero" if actual else "zero"] += 1
        schubert.cache_clear()
    print("n", n, "nonzero", tested["nonzero"], "zero", tested["zero"], flush=True)


if __name__ == "__main__":
    for n in (4, 5, 6, 8, 10):
        cross_check(n)

