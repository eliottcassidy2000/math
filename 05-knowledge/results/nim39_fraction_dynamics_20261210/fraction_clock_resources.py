"""Exact Pareto frontier for smooth registers marking 4/3 at 19, 37 and 61."""
from itertools import permutations

from fraction_clock_703 import height, multiplier, run


MODULI = (19, 37, 61)
NATIVE = (2, -1)
DROP = (-70, -19)
LOW_PEAK = 2**106
SHORT_RULE_PEAK = 2**70*3**36


def registers(cap):
    cells = {}
    for x in range(cap.bit_length()):
        y, value = 0, 2**x
        while value <= cap:
            cells[x,y] = value
            y += 1
            value *= 3
    return cells


def intact_orbits(cap, ternary_modulus=18, period=90):
    signatures = {(x % 36, y % ternary_modulus, (x+y) % period) for x,y in registers(cap)}
    roots = set()
    for a,b,c in signatures:
        orbit = [((a+2*i)%36, (b-i)%ternary_modulus, (c+i)%period) for i in range(period)]
        if all(k in signatures for k in orbit):
            roots.add(min(orbit))
    return len(roots)


def least_peak(rules, cells):
    settled = set()
    best = None
    for seed in cells:
        if seed in settled:
            continue
        x,y = seed
        path, index = [], {}
        while (x,y) in cells and (x,y) not in settled:
            if (x,y) in index:
                cycle = path[index[x,y]:]
                steps = {(b[0]-a[0], b[1]-a[1])
                         for a,b in zip(cycle,cycle[1:]+cycle[:1])}
                if NATIVE in steps:
                    peak = max(cells[p] for p in cycle)
                    best = peak if best is None else min(best, peak)
                break
            index[x,y] = len(path)
            path.append((x,y))
            step = next((s for s in rules if x+s[0]>=0 and y+s[1]>=0),None)
            if step is None:
                break
            x, y = x+step[0], y+step[1]
        settled.update(path)
    return best


def main():
    assert (intact_orbits(LOW_PEAK-1), intact_orbits(LOW_PEAK)) == (0,1)
    tetra_peak = 2**178 * 3**18
    assert [intact_orbits(cap,36,180) for cap in (tetra_peak-1,tetra_peak)] == [0,1]
    assert run([(-178,-1),NATIVE,(-34,35)],(0,17),MODULI+(5,)) == (1,174,5)
    long_rules = [(-106,17),NATIVE,(-34,35)]
    assert run(long_rules, (0,17), MODULI) == (1,87,2)
    cells = registers(SHORT_RULE_PEAK)
    assert least_peak(long_rules,cells) == LOW_PEAK

    # Both valuations of a reduced instruction of height < 2^106 have
    # magnitude <= 106, since the smaller of the two primes is two.
    rules = [(i,j) for i in range(-106,107) for j in range(-106,107)
             if height(i,j)<LOW_PEAK and all(multiplier(i,j,p)==multiplier(*NATIVE,p)
                                            for p in MODULI)]
    assert set(rules) == {DROP,NATIVE,(-34,35),(38,-37),(74,17)}
    for length in range(2,len(rules)+1):
        for program in permutations(rules,length):
            if DROP not in program or NATIVE not in program:
                continue
            result = least_peak(program,cells)
            assert result is None or result == SHORT_RULE_PEAK
    short_rules = [DROP,(38,-37),(-34,35),NATIVE]
    run(short_rules,(0,17),MODULI)
    assert least_peak(short_rules,cells) == SHORT_RULE_PEAK
    print('Pareto vertices (instruction height, peak register):',
          (height(*DROP),SHORT_RULE_PEAK), (LOW_PEAK,LOW_PEAK))


if __name__ == '__main__':
    main()
