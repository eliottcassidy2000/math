# Usage: python3 collatz_marked_gap_width.py lengths.csv
import csv, sys
S = 10**75
def log_bounds(q):
    total = sum(2*S // ((2*j+1)*q**(2*j+1)) for j in range(160))
    return total, total+160+4*S//q**321+1
l2, _ = log_bounds(3)
_, u3 = log_bounds(2)
def cost(t): return 2*(3**t - 2**t)
ans = []
with open(sys.argv[1]) as file:
    for row in csv.DictReader(file):
        n,k,h = (int(row[key]) for key in ('ordinary_steps','odd_steps','halvings'))
        D = 3*(h*l2-k*u3)
        U = k*S
        assert D > 0 and n == k+h
        low, high = 0, k-1
        while low < high:
            s = (low+high)//2
            B = 3*s+1
            q,r = divmod(k-s-1,B)
            if q >= 300:
                assert D*cost(300) >= U
                high_enough = False
            else:
                high_enough = D*((B-r)*cost(q)+r*cost(q+1)) < U
            if high_enough: high = s
            else: low = s+1
        ans.append((low,n))
assert len(ans)==447
assert min(ans)==(42172130168344,11115567857750527)
print(len(ans), min(ans))
