"""Independent local and index checks for the Rule 30 black-run margin."""

def check(ok):
    if not ok:
        raise ArithmeticError("failed control")


def reset_control():
    for p in range(1, 7):
        for a in range(1 << p):
            for b in range(1, 1 << p):
                for initial in (0, 1):
                    x = [initial]
                    for t in range(3 * p):
                        i = t % p
                        x.append(((a >> i) & 1) ^ (((b >> i) & 1) | x[-1]))
                    check(x[p:2*p] == x[2*p:3*p])
    # The neighboring column can double the period if the reset is absent.
    check((1 ^ (0 | 0)) == 1 and (1 ^ (0 | 1)) == 0)


def interval_control():
    # Worst allowed parameters for the contradictory bound. For each residue
    # modulo five, only the first start at the scale is needed for this test.
    for c in range(1, 14):
        p = 1 << c
        h = 1 + 6*c*p
        j = 6*c-1
        end = j + 4*p
        for a in range(16*p*p, 16*p*p+5):
            length = (3*a+24-18*c+4)//5
            for k in range(j, end+1):
                lo = max(0, (a-length+2-k)//2)
                hi = (a-k-1)//5
                check(hi-lo+1 >= (p if k == end else 2))
                for s in (lo, hi):
                    check(0 <= s <= a)
                    check(a-length+1-2*s <= k and k+1 <= a-5*s)
                    check(a-s >= h+(k-j)*p)


def seed_control():
    # Signed sites, independently of the left-edge recurrence. At each age
    # check the longest black run visible in the sample, truncated at its end.
    rows = [{0}]
    for t in range(1023):
        row = rows[-1]
        rows.append({i for i in range(-t-1, t+2)
                     if (i-1 in row) != (i in row or i+1 in row)})
    length = 0
    black = 0
    for a in range(len(rows)-1, -1, -1):
        length = length + 1 if 0 in rows[a] else 0
        black += length > 0
        if a >= 64:
            check(5*length + 9*(a.bit_length()-1) <= 3*a+68)
        for s in range(min(a+1, (length+2)//3)):
            for i in range(-length+1-s, -4*s+1):
                check((i in rows[a-s]) == (i % 2 == 0))
    for c in (1, 2, 3, 4):
        p = 1 << c
        for t in range(1+6*c*p, len(rows)-p):
            for k in range(6*c+1):
                check((k-t in rows[t]) == (k-t-p in rows[t+p]))
    print("black cells in first 1024 center ticks", black)


if __name__ == "__main__":
    reset_control()
    interval_control()
    seed_control()
    print("all controls passed")
