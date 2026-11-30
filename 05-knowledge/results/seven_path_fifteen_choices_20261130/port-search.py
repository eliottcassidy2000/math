"""Read the path coefficients from ports.cpp and optimize integer midpoints."""
import argparse
import subprocess
from fractions import Fraction
from math import isqrt


def load(executable, m):
    raw = subprocess.check_output([executable, str(m)], text=True)
    tables = {}
    for row in raw.splitlines():
        mask, entry, h, a, b, c, cycles = map(int, row.split())
        tables[mask, entry] = (h, a, b, c, cycles)
    return tables


def edge_profiles(rows, m, golden=False):
    result = {}
    for (mask, entry), src in rows.items():
        h, a, b, c, cycles = src
        if golden and (h, cycles) != (55, 3):
            continue
        for bit in range(m * (m - 1) // 2):
            other = mask ^ (1 << bit)
            if not golden and other < mask:
                continue
            dst = rows[other, entry]
            result.setdefault((src[:4], dst[:4]), (mask, entry, bit, cycles, dst[-1]))
    return result


def two_adic_widths(linear, constant, sign, limit):
    if not linear:
        return None if constant == sign else []
    val, rem = divmod(sign - constant, linear)
    power = val + 2
    if rem or power < 2 or (power & (power - 1)):
        return []
    width = power.bit_length() - 1
    return [width] if width <= limit else []


def nearest(executable, max_m, p, golden=False):
    target = (1 << (p-1)) * ((1 << p)-1)
    limit = 2*p
    optimal = None
    for m in range(1, max_m+1):
        rows = load(executable, m)
        pairs = edge_profiles(rows, m, golden)
        if golden and pairs:
            print('55 with three cycles, distinct port polynomials',
                  sorted({left for left, _ in pairs}))
        for (left, right), tags in pairs.items():
            h, a, b, c = left
            dh, da, db, dc = (v-u for u,v in zip(left,right))
            for width in range(1, limit+1):
                x = (1 << width) - 2
                for sign in (-2,2):
                    choices = two_adic_widths(db+dc*x, dh+da*x, sign, limit)
                    h_origin = h+a*x+sign//2
                    slope = b+c*x
                    if choices is None:
                        if slope == 0 or target <= h_origin:
                            choices = [1]
                        else:
                            ideal_power = (target-h_origin)//slope + 2
                            low = min(limit, max(1, ideal_power.bit_length()-1))
                            choices = {low,min(limit,low+1)}
                    for other_width in choices:
                        midpoint = h_origin+slope*((1 << other_width)-2)
                        row = (abs(midpoint-target), midpoint-target, m, tags,
                               width, other_width, sign, left, right)
                        if optimal is None or row < optimal:
                            optimal = row
    return optimal


def power_form(profile):
    h, a, b, c = profile
    return c, a-2*c, b-2*c, h-2*a-2*b+4*c


def width_of_ratio(num, den):
    if not den or num % den:
        return None
    value = num // den
    if value < 2 or value & (value-1):
        return None
    return value.bit_length()-1


def finite_zeros(c, a, b, d):
    """All positive dyadic zeros of cUV+aU+bV+d, failing if a ray exists."""
    result = set()
    if c:
        product = a*b - c*d
        if product == 0:
            if width_of_ratio(-b, c) or width_of_ratio(-a, c):
                raise ValueError('infinite axis')
            return result
        for f in range(1, isqrt(abs(product))+1):
            if product % f:
                continue
            for div in {f,-f,product//f,-product//f}:
                u = width_of_ratio(div-b, c)
                v = width_of_ratio(product//div-a, c)
                if u and v:
                    result.add((u,v))
    elif not a or not b:
        if (not a and not b and not d) or width_of_ratio(-d, a or b):
            raise ValueError('infinite axis or plane')
    elif not d:
        if a*b < 0:
            first, second = sorted((abs(a),abs(b)))
            if second % first == 0 and (second//first).bit_count() == 1:
                raise ValueError('infinite diagonal')
    else:
        bound = (abs(d) & -abs(d)).bit_length()-1
        for i in range(1, bound+1):
            v = width_of_ratio(-d-a*(1<<i), b)
            u = width_of_ratio(-d-b*(1<<i), a)
            if v:
                result.add((i,v))
            if u:
                result.add((u,i))
    return result


def classify(executable, maximum):
    flat = set()
    target_rays = {}
    for m in range(1, maximum+1):
        rows = load(executable, m)
        golden_edges = edge_profiles(rows, m, golden=True) if m == 5 else {}
        for (src,dst), tags in golden_edges.items():
            left, right = power_form(src), power_form(dst)
            c,a,b,d = [v-u for u,v in zip(left,right)]
            for sign in (-2,2):
                for u,v in finite_zeros(c,a,b,d-sign):
                    h0 = sum(k*g for k,g in zip(left,(1<<(u+v),1<<u,1<<v,1)))
                    flat.add((u,v,h0,h0+sign,tags[-1]))
        for (src,dst), tags in edge_profiles(rows, m).items():
            left, right = power_form(src), power_form(dst)
            c,a,b,d = left
            e,f,g,k = right
            assert max(map(abs, left + right)) <= 175
            if not c or c != e or c & (c-1) or abs(d-k) != 2:
                continue
            for i in range(-16,9):
                j = -c.bit_length()-i
                if not -16 <= j <= 8:
                    continue
                x,y = Fraction(2)**i,Fraction(2)**j
                if (a-f)*x+(b-g)*y != 0:
                    continue
                slope = a*x+b*y+Fraction(1,2)
                if abs(slope) <= Fraction(1,4):
                    offset = slope,(d+k)//2
                    target_rays[offset] = target_rays.get(offset,0)+1
    print('All positive widths at a 55/3 source:', sorted(flat))
    print('Competitive asymptotic rays (slope,constant):', target_rays)


if __name__ == '__main__':

    parser = argparse.ArgumentParser()
    parser.add_argument('executable')
    parser.add_argument('--max-core', type=int, default=5, choices=range(1,7))
    parser.add_argument('--exponent', type=int, default=61)
    parser.add_argument('--golden', action='store_true')
    parser.add_argument('--classify', action='store_true')
    args = parser.parse_args()
    if args.classify:
        classify(args.executable, args.max_core)
    else:
        print('optimum', nearest(args.executable, args.max_core, args.exponent, args.golden))
