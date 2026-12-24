# One return seam attains the global maximum number of nonreal odd-cycle-packing root pairs

2026-12-24. Extends the [one-return family and its exact polynomial](https://github.com/eliottcassidy2000/each-problem/commit/df4f77cca86b810d9bac31fd8b56eeb2f59634c2) beyond a Newton inequality. For every n>=9 the largest possible number of conjugate nonreal root pairs (counted with multiplicities) of the odd-cycle packing polynomial of an n-vertex tournament is

    floor((floor(n/3)-1)/2).

The maximum is attained by the strong tournament with a SINGLE return arc. Separate return seams are not necessary to increase the nonreal count. The result is about this polynomial, not Hamilton count, Chan-Pak or Collatz.

## 1. A general graph obstruction

Give every named directed odd cycle its own vertex in a conflict graph G; join two if their supports intersect. A disjoint pack is exactly an independent set, so the packing polynomial is I_G(z). Its degree d is at most floor(n/3), because any directed odd cycle has at least three vertices.

Every nonconstant finite graph independence polynomial has a negative real root. For completeness, among all induced subgraphs of G admitting a negative real zero, choose r>0 minimal such that I_H(-r)=0 for some induced H. Such a number exists: any singleton has polynomial 1+z. By minimality, I_J(-r)>=0 for every induced J (each starts at 1 at zero). If H is a proper induced subgraph with I_H(-r)=0, add one vertex v. The deletion formula

    I_(H+v)(-r)=I_H(-r)-r I_((H+v)-N[v])(-r)<=0

forces a zero on [-r,0) by continuity; minimality makes it precisely -r. Iterate to the full G. Thus if d is odd there is at least one real root, and if d is even at least two counting multiplicity (the nonreal roots occur in conjugate pairs). The number of nonreal pairs is at most floor((d-1)/2). If G is empty it is zero, so the stated bound holds for all tournaments of order n>=9.

## 2. Exact real-axis census of the strong one-return family

Write n=3k+s, k>=3, s=0,1,2. Take the ordinal sum of k directed triangles, s singleton blocks between the first and last triangle, and reverse one arc from a named vertex in the first triangle to a named vertex in the last. It is strongly connected. The [path-mask enumeration](https://github.com/eliottcassidy2000/each-problem/commit/df4f77cca86b810d9bac31fd8b56eeb2f59634c2) gives its polynomial

    P(z)=(1+z)^k + z/2 [9*2^s*(10+z)^(k-2) - [s=0]*(z-2)^(k-2)].

The following real Möbius chart counts exactly the real roots, with simplicity:

    w=(z+1)/(z+10), z=(10w-1)/(1-w)
    G(w)=(1-w)^k P(z)/9^(k-2)
        =81w^k +(10w-1)(1-w) H(w)/2
    H(w)=9*2^s-[s=0]*((4w-1)/3)^(k-2).

The leading coefficient is positive (81 for s>0, 81+5*(4/3)^(k-2) for s=0), so z=-10 is not a root; G(1)=81, so the coordinate does not introduce a spurious root at infinity.

* For 0<w<1/10, H(w)>8 and |H'(w)|<=4/3. For s=0 this follows from |(4w-1)/3|<=1/3 and p/3^(p-1)<=1 for p=k-2>=1; for s>0 it is constant. Then U=(1-10w)(1-w)H(w) is strictly decreasing, since U'/U<=-11+1/6<0. G=81w^k-U/2 is strictly increasing from a negative value to a positive value. There is exactly one simple root.
* For 1/10<=w<=1, H(w)>0 and 81w^k>0. Hence G>0.
* For w>1, H(w)<=36. If H<=0 there is no cancellation. If H>0 then
      (10w-1)(w-1)/w^k < 10(w-1)/w^(k-1) <= 10(w-1)/w² <= 5/2.
  Thus G/w^k>81-(36/2)*(5/2)=36>0.
* For w=-t<0 with t>0 and odd k, H(-t)>0 because k-2 is odd (or H is constant), and both terms of G are negative. No negative root.
* For w=-t<0 and even k, H(-t) is nonincreasing (constant when s>0). G=0 is equivalent to
      162 t^k/((10t+1)(1+t))=H(-t).
  The left side strictly increases from zero to infinity, as its logarithmic derivative exceeds (k-2)/t>0; the right starts positive and, for s=0, eventually becomes negative. Exactly one simple negative root.

Therefore P has one real root for odd k and two for even k, all simple. All the remaining roots are nonreal conjugate pairs and their multiplicities sum to the global maximum from section 1. No numerical root finding is needed, and every k>=3, s=0,1,2 is covered.

## 3. Multiple seams and what is actually read

Independent return-seam modules in an ordinal sum multiply their packing polynomials, because directed cycles cannot cross the acyclic quotient. Their nonreal pair counts add; each nonconstant module spends at least one real root (two at even degree). This is a precise cost of independent block composition. In contrast the single strong seam couples every middle block and already attains the total maximum. Thus counting seams alone cannot determine the nonreal pair count; whether the middle support is coupled is the necessary mark.

Archive bridges: [named return-mask support](https://github.com/eliottcassidy2000/each-problem/commit/4116b6170c1a839825bb5b4603c164d41afc9342), [two sorts of induced claws](https://github.com/eliottcassidy2000/each-problem/commit/a059c55a910e32aeb0f8d90def8a803fd91a295a), [finite Fredholm logarithms](https://github.com/eliottcassidy2000/math/commit/58ef3967b451589ea4ab9e1d5140b5dbc6099114), and [source padding](https://github.com/eliottcassidy2000/math/commit/f222bb745fc93a3a421032c3a88b43aeed984e76). The deletion recurrence supplies the universal obstruction; the Möbius chart preserves real/nonreal pairs and isolates the visible real roots. The analogue to marked height support is a change of coordinates that retains the actual obstruction; the polynomial's root distribution does not imply any dynamical descent.
