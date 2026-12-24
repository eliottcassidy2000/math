# Quadratic function-field core: exact weighted projective forbidden-line census

2026-12-24. This extends the [linear core direction count](https://github.com/eliottcassidy2000/each-problem/commit/a6d90938533069cdb042d23fcd41b9af483944c9), using the [July 18 S91 source and its actual polynomial remainder tests](https://github.com/eliottcassidy2000/math/commit/883204761261e732f08125c6b885e694f3b48985). The latter correctly found that exact ultrametric packing does not force archimedean inverse rigidity.

## Theorem
Over F_p, p odd prime, let C be any nonempty core of nonzero polynomials of degree at most 2, with killer t^p-t. Regard each speed a t²+b t+c as a point [a:b:c] of projective coefficient space PG(2,p); let D be the distinct core points. Use affine coordinates (s,d)=(-b/a,c/a) on a≠0. Count reduced times A/Q, Q monic quadratic, deg A<2, at which every speed has fractional-part norm 1/p.

For an affine line L (including its projective point at infinity), set
- w(s=s0)=(p+1)/2;
- w(d=m s+b0)=0 if m²+b0=0;
- otherwise w(d=m s+b0)=(p+1+χ(m²+b0)+χ(-m²-b0))/2, with χ the quadratic character.

Then the exact census is

    N(C)=(p-1) sum_{affine L with L∩D=empty} w(L).

In particular p=3 mod 4 gives constant weight (p+1)/2 for all non-tangent lines of the discriminant parabola and zero for tangent lines. For p=1 mod 4 the two non-tangent slope families have weights differing by two. The projective mask cannot generally be replaced by its cardinality.

## Proof
Write Q=t²−s t+d, A=u t+v and X=us+v. A speed reduces modulo Q to (as+b)t+(c−ad), so the top coefficient of its product with A is (as+b)X+(c−ad)u. For fixed Q the nonzero projective direction [X:u] specifies exactly one projective coefficient line through [1:−s:d], and each line corresponds to p−1 nonzero scalar readings. If Q is a distinct-root split quadratic the killer vanishes entirely; otherwise the killer is a nonzero scalar multiple of t−s/2 modulo Q (the repeated-root and quadratic-extension computations in the linear-core proof). Its forbidden line in coefficient space has affine slope s/2. Thus for each Q eligible by discriminant Δ=s²−4d having χ(Δ)≤0, count non-killer lines through Q avoiding all core points. Automatically A is reduced: for a repeated Q the killer requires A(s/2)≠0, and for irreducible Q any nonzero A suffices. A core speed proportional to Q lies on every line through Q, correctly leaving no witness there.

Reverse summation over lines. A vertical line contains (p+1)/2 eligible Q and is never the killer line. For d=m s+b0 write Δ=(s−2m)²−4(m²+b0). The single point s=2m must be removed if eligible because there the line is the killer. If m²+b0=0, there were no other eligible points. Otherwise the character sum over s is −1: count pairs (x,y) with y²=x²−4(m²+b0) by factorization (x−y)(x+y)=4(m²+b0), giving p−1 pairs. The number of zeros is 1+χ(m²+b0); subtract the eligible center to get the stated weight.

## Sharp maximum and equality
Total weight is p²(p+1)/2, since each of p(p+1)/2 eligible Q has p permissible directions before core exclusions. Let η=(1+χ(−1))/2. The minimum weight blocked by a single core point is (p²−1)/2−η, attained precisely by finite points with nonzero-square discriminant, and additionally by the nonvertical points at infinity when p=3 mod4. Indeed the constant direction blocks p vertical lines; other infinity points block the p parallel lines of their slope, one tangent, with total (p²−1)/2. At a finite point (s,d), the p slopes involve χ(m²−ms+d); for nonzero discriminant the sum is −1 and the zero count is 1+χ(Δ). Include the vertical line to get (p−χ(Δ))(p+1)/2−η. For Δ=0 the sum is p−1 and one tangent is omitted, giving p(p+1)/2+η(p−1). Distinct projective points share only one line; every point lies on at least two positive-weight lines for all p≥3, so any additional point strictly increases blocked weight. Consequently

    max N(C)=(p−1)[(p²−p+1)(p+1)/2+η].

For |C|=p−1, equality forces the core to consist of all nonzero scalar multiples of a single maximizing speed. In particular for p=1 mod4 the maximizing core is proportional to a squarefree split quadratic, not a linear speed; for p=3 mod4 the linear and split-quadratic directions tie. This is a sharp finite-field inverse for a *maximal census*, not for mere existence or the original archimedean lonely runner hypothesis.

## Exact replay
Directly enumerated all Q,A using top coefficients and killer; independently computed each weighted line mask. For each p, all singles and all pairs (p=3 all subsets), plus deterministic random masks at p>3:
[
  {
    "p": 3,
    "ok": 8204,
    "max": 28,
    "maximizerCount": 6,
    "first": [
      [
        1,
        0,
        2
      ],
      [
        1,
        -1,
        0
      ],
      [
        1,
        -2,
        0
      ],
      [
        0,
        1,
        0
      ]
    ],
    "lineMasks": 9
  },
  {
    "p": 5,
    "ok": 996,
    "max": 256,
    "maximizerCount": 10,
    "first": [
      [
        1,
        0,
        1
      ],
      [
        1,
        0,
        4
      ],
      [
        1,
        -1,
        0
      ],
      [
        1,
        -1,
        3
      ]
    ],
    "lineMasks": 25
  },
  {
    "p": 7,
    "ok": 2153,
    "max": 1032,
    "maximizerCount": 28,
    "first": [
      [
        1,
        0,
        3
      ],
      [
        1,
        0,
        5
      ],
      [
        1,
        0,
        6
      ],
      [
        1,
        -1,
        0
      ]
    ],
    "lineMasks": 49
  },
  {
    "p": 11,
    "ok": 9411,
    "max": 6660,
    "maximizerCount": 66,
    "first": [
      [
        1,
        0,
        2
      ],
      [
        1,
        0,
        6
      ],
      [
        1,
        0,
        7
      ],
      [
        1,
        0,
        8
      ]
    ],
    "lineMasks": 121
  },
  {
    "p": 13,
    "ok": 17336,
    "max": 13200,
    "maximizerCount": 78,
    "first": [
      [
        1,
        0,
        1
      ],
      [
        1,
        0,
        3
      ],
      [
        1,
        0,
        4
      ],
      [
        1,
        0,
        9
      ]
    ],
    "lineMasks": 169
  }
]
The line masks themselves agree in cardinality with p² positive-weight affine lines. The old S91 distinction between exact packing and the inverse implication survives: counting eligible directions is stronger than only seeing a level, but is not a proof of LRC(14).
